// Cohesive planetary self-gravity driver (~280 lines): selects exact O(N^2) pairwise evaluation for small
// bodies or Barnes (1990) target-group octree + Google Highway SIMD evaluation for large meshes (docs/credits.md).
#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <atomic>
#include <cmath>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <vector>

namespace derivean::simulation::gravity {
namespace {
struct ForceAccumulator {
    world::CompensatedSum forceX;
    world::CompensatedSum forceY;
    world::CompensatedSum forceZ;
};

std::expected<GravityMechanics, GravityMechanicsError> computeDirectMechanics(
    const GravityView& field, std::span<const double> selfEnergiesJoules, std::stop_token cancellation) {
    const std::size_t count = field->massesKilograms.size();
    std::vector<ForceAccumulator> accumulators(count);
    world::CompensatedSum potentialEnergy;
    for (std::size_t point = 0; point < count; ++point) {
        world::accumulate(potentialEnergy, selfEnergiesJoules[point]);
    }

    for (std::size_t first = 0; first < count; ++first) {
        if (cancellation.stop_requested()) {
            return std::unexpected(GravityMechanicsError{"Gravity integration cancelled"});
        }
        const double firstMassKilograms = field->massesKilograms[first];
        const core::Vector3Double firstCentroidMeters = field->centroidsMeters[first];
        const double firstRadiusMeters = field->equivalentRadiiMeters[first];

        for (std::size_t second = first + 1; second < count; ++second) {
            const double softeningRadiusMeters =
                pairwiseSofteningRadiusMeters(firstRadiusMeters, field->equivalentRadiiMeters[second]);
            GravitySample sample{};
            if (!tryEvaluateSphereSample(field->centroidsMeters[second], field->massesKilograms[second],
                                         softeningRadiusMeters, firstCentroidMeters, sample)) {
                const auto fallback =
                    evaluateSphereSample(field->centroidsMeters[second], field->massesKilograms[second],
                                         softeningRadiusMeters, firstCentroidMeters);
                if (!fallback) {
                    return std::unexpected(GravityMechanicsError{fallback.error(), first, second});
                }
                sample = *fallback;
            }
            const double mutualEnergyJoules = firstMassKilograms * sample.potentialJoulesPerKilogram;
            if (!std::isfinite(mutualEnergyJoules) || !(mutualEnergyJoules < 0.0)) {
                return std::unexpected(
                    GravityMechanicsError{"Unrepresentable total gravitational energy", first, second});
            }
            const core::Vector3Double forceOnFirstNewtons =
                core::scaleVector(sample.accelerationMetersPerSecondSquared, firstMassKilograms);
            if (!core::finitePosition(forceOnFirstNewtons)) {
                return std::unexpected(
                    GravityMechanicsError{"Unrepresentable gravitational force in newtons", first, second});
            }
            world::accumulate(accumulators[first].forceX, forceOnFirstNewtons.coordinateX);
            world::accumulate(accumulators[first].forceY, forceOnFirstNewtons.coordinateY);
            world::accumulate(accumulators[first].forceZ, forceOnFirstNewtons.coordinateZ);
            world::accumulate(accumulators[second].forceX, -forceOnFirstNewtons.coordinateX);
            world::accumulate(accumulators[second].forceY, -forceOnFirstNewtons.coordinateY);
            world::accumulate(accumulators[second].forceZ, -forceOnFirstNewtons.coordinateZ);
            world::accumulate(potentialEnergy, mutualEnergyJoules);
        }
    }

    const double totalPotentialEnergyJoules = world::combined(potentialEnergy);
    if (!std::isfinite(totalPotentialEnergyJoules) || !(totalPotentialEnergyJoules < 0.0)) {
        return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy"});
    }

    std::vector<VolumeGravity> volumes;
    volumes.reserve(count);
    for (std::size_t point = 0; point < count; ++point) {
        const core::Vector3Double forceNewtons{world::combined(accumulators[point].forceX),
                                               world::combined(accumulators[point].forceY),
                                               world::combined(accumulators[point].forceZ)};
        const core::Vector3Double meanAccelerationMetersPerSecondSquared =
            core::scaleVector(forceNewtons, 1.0 / field->massesKilograms[point]);
        if (!core::finitePosition(forceNewtons) || !core::finitePosition(meanAccelerationMetersPerSecondSquared)) {
            return std::unexpected(
                GravityMechanicsError{"invalid gravity interaction for source " + std::to_string(point), point});
        }
        volumes.push_back(VolumeGravity{field->centroidsMeters[point],
                                        meanAccelerationMetersPerSecondSquared,
                                        forceNewtons,
                                        {0.0, 0.0, 0.0},
                                        selfEnergiesJoules[point]});
    }
    return GravityMechanics{field, std::move(volumes), totalPotentialEnergyJoules};
}

std::expected<void, GravityMechanicsError> storeBarnesHutSample(const GravityField& field,
                                                                std::span<const double> selfEnergiesJoules,
                                                                std::size_t point, const GravitySample& sample,
                                                                VolumeGravity& volumeOut, double& halfMutualEnergyOut) {
    const double massKilograms = field.massesKilograms[point];
    const core::Vector3Double meanAccelerationMetersPerSecondSquared = sample.accelerationMetersPerSecondSquared;
    const core::Vector3Double forceNewtons = core::scaleVector(meanAccelerationMetersPerSecondSquared, massKilograms);
    const double halfMutualEnergyJoules = 0.5 * (massKilograms * sample.potentialJoulesPerKilogram);
    if (!core::finitePosition(forceNewtons) || !core::finitePosition(meanAccelerationMetersPerSecondSquared) ||
        !std::isfinite(halfMutualEnergyJoules) || !(halfMutualEnergyJoules < 0.0)) {
        return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy", point});
    }
    halfMutualEnergyOut = halfMutualEnergyJoules;
    volumeOut = VolumeGravity{field.centroidsMeters[point],
                              meanAccelerationMetersPerSecondSquared,
                              forceNewtons,
                              {0.0, 0.0, 0.0},
                              selfEnergiesJoules[point]};
    return {};
}

std::expected<void, GravityMechanicsError> evaluateBarnesHutGroup(
    const GravityField& field, std::span<const double> selfEnergiesJoules, std::uint32_t groupNodeIndex,
    BarnesHutGroupScratch& scratch, std::vector<GravitySample>& groupSamplesBuffer, std::span<VolumeGravity> volumes,
    std::span<double> halfMutualEnergiesJoules) {
    const BarnesHutNode& groupNode = field.tree.nodes[groupNodeIndex];
    groupSamplesBuffer.resize(groupNode.entryCount);
    const auto evaluatedGroup = evaluateBarnesHutTargetGroup(field, groupNodeIndex, scratch, groupSamplesBuffer);
    if (!evaluatedGroup) {
        return std::unexpected(GravityMechanicsError{evaluatedGroup.error().second, evaluatedGroup.error().first});
    }
    const std::uint32_t* bodySourceIndices = field.tree.bodySourceIndices.data();
    for (std::uint32_t localTarget = 0U; localTarget < groupNode.entryCount; ++localTarget) {
        const std::size_t point = bodySourceIndices[groupNode.firstEntry + localTarget];
        auto stored = storeBarnesHutSample(field, selfEnergiesJoules, point, groupSamplesBuffer[localTarget],
                                           volumes[point], halfMutualEnergiesJoules[point]);
        if (!stored) {
            return std::unexpected(std::move(stored.error()));
        }
    }
    return {};
}

std::expected<GravityMechanics, GravityMechanicsError> computeBarnesHutMechanics(
    const GravityView& field, std::span<const double> selfEnergiesJoules, std::stop_token cancellation,
    core::WorkQueue* workQueue) {
    const std::size_t count = field->massesKilograms.size();
    std::vector<VolumeGravity> volumes(count);
    std::vector<double> halfMutualEnergiesJoules(count, 0.0);

    constexpr std::uint32_t targetGroupMaximumBodyCount = 32U;
    const std::vector<std::uint32_t> targetGroups =
        collectBarnesHutTargetGroups(field->tree, targetGroupMaximumBodyCount);
    const std::size_t groupCount = targetGroups.size();

    if (workQueue != nullptr && count > directSummationVolumeLimit && groupCount > 1U) {
        constexpr std::size_t groupsPerTask = 8U;
        const std::size_t taskCount = (groupCount + groupsPerTask - 1U) / groupsPerTask;
        std::atomic<std::size_t> firstFailurePoint{count};
        std::atomic<bool> cancelled{false};
        std::mutex failureMutex;
        std::optional<GravityMechanicsError> firstFailure;

        workQueue->runBatch(taskCount, [&](std::size_t taskIndex) {
            BarnesHutGroupScratch scratch;
            scratch.unsoftenedPositionsXMeters.reserve(1024U);
            scratch.unsoftenedPositionsYMeters.reserve(1024U);
            scratch.unsoftenedPositionsZMeters.reserve(1024U);
            scratch.unsoftenedGravitationalParameters.reserve(1024U);
            scratch.nearBodyEntries.reserve(128U);
            std::vector<GravitySample> groupSamplesBuffer;
            groupSamplesBuffer.reserve(targetGroupMaximumBodyCount);

            const std::size_t beginGroup = taskIndex * groupsPerTask;
            const std::size_t endGroup = std::min(beginGroup + groupsPerTask, groupCount);
            for (std::size_t groupIndex = beginGroup; groupIndex < endGroup; ++groupIndex) {
                if (cancelled.load(std::memory_order_relaxed)) {
                    return;
                }
                if (cancellation.stop_requested()) {
                    cancelled.store(true, std::memory_order_relaxed);
                    return;
                }
                auto evaluated = evaluateBarnesHutGroup(*field, selfEnergiesJoules, targetGroups[groupIndex], scratch,
                                                        groupSamplesBuffer, volumes, halfMutualEnergiesJoules);
                if (!evaluated) {
                    const std::lock_guard lock{failureMutex};
                    const std::size_t failedPoint = evaluated.error().point.value_or(0U);
                    if (failedPoint < firstFailurePoint.load(std::memory_order_relaxed)) {
                        firstFailurePoint.store(failedPoint, std::memory_order_relaxed);
                        firstFailure = std::move(evaluated.error());
                    }
                }
            }
        });

        if (cancelled.load(std::memory_order_relaxed) || cancellation.stop_requested()) {
            return std::unexpected(GravityMechanicsError{"Gravity integration cancelled"});
        }
        if (firstFailure) {
            return std::unexpected(std::move(*firstFailure));
        }
    } else {
        BarnesHutGroupScratch scratch;
        scratch.unsoftenedPositionsXMeters.reserve(1024U);
        scratch.unsoftenedPositionsYMeters.reserve(1024U);
        scratch.unsoftenedPositionsZMeters.reserve(1024U);
        scratch.unsoftenedGravitationalParameters.reserve(1024U);
        scratch.nearBodyEntries.reserve(128U);
        std::vector<GravitySample> groupSamplesBuffer;
        groupSamplesBuffer.reserve(targetGroupMaximumBodyCount);
        for (std::size_t groupIndex = 0U; groupIndex < groupCount; ++groupIndex) {
            if (cancellation.stop_requested()) {
                return std::unexpected(GravityMechanicsError{"Gravity integration cancelled"});
            }
            auto evaluated = evaluateBarnesHutGroup(*field, selfEnergiesJoules, targetGroups[groupIndex], scratch,
                                                    groupSamplesBuffer, volumes, halfMutualEnergiesJoules);
            if (!evaluated) {
                return std::unexpected(std::move(evaluated.error()));
            }
        }
    }

    // Strict index-ordered compensated summation ensures bitwise identity across any worker thread count.
    world::CompensatedSum potentialEnergy;
    for (std::size_t point = 0U; point < count; ++point) {
        world::accumulate(potentialEnergy, selfEnergiesJoules[point]);
        world::accumulate(potentialEnergy, halfMutualEnergiesJoules[point]);
    }
    const double totalPotentialEnergyJoules = world::combined(potentialEnergy);
    if (!std::isfinite(totalPotentialEnergyJoules) || !(totalPotentialEnergyJoules < 0.0)) {
        return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy"});
    }
    return GravityMechanics{field, std::move(volumes), totalPotentialEnergyJoules};
}
} // namespace

std::expected<GravityMechanics, GravityMechanicsError> gravityMechanicsWithDiagnostics(const GravityView& field,
                                                                                       std::stop_token cancellation,
                                                                                       core::WorkQueue* workQueue) try {
    if (!field) {
        return std::unexpected(GravityMechanicsError{"missing gravity field"});
    }
    const std::size_t count = field->massesKilograms.size();
    if (count == 0) {
        return GravityMechanics{field, {}, 0.0};
    }

    std::vector<double> selfEnergiesJoules;
    selfEnergiesJoules.reserve(count);
    for (std::size_t point = 0; point < count; ++point) {
        const auto selfEnergy =
            sphereSelfEnergyJoules(field->massesKilograms[point], field->equivalentRadiiMeters[point]);
        if (!selfEnergy) {
            return std::unexpected(GravityMechanicsError{selfEnergy.error(), point, point});
        }
        selfEnergiesJoules.push_back(*selfEnergy);
    }

    if (count <= directSummationVolumeLimit) {
        return computeDirectMechanics(field, selfEnergiesJoules, std::move(cancellation));
    }
    return computeBarnesHutMechanics(field, selfEnergiesJoules, std::move(cancellation), workQueue);
} catch (const std::bad_alloc&) {
    return std::unexpected(GravityMechanicsError{"gravity interaction allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(GravityMechanicsError{"gravity interactions exceed storage capacity"});
}

std::expected<GravityMechanics, std::string> gravityMechanics(const GravityView& field) {
    return gravityMechanicsWithDiagnostics(field).transform_error([](GravityMechanicsError&& failure) {
        return std::move(failure.reason);
    });
}
} // namespace derivean::simulation::gravity
