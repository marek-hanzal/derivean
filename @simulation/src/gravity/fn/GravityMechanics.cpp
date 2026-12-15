#include "gravity/constant/BarnesHutParameters.hpp"
#include "gravity/fn/BarnesHutTree.hpp"
#include "gravity/fn/Gravity.hpp"
#include "gravity/fn/SphereKernel.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include <cmath>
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
        const world::Vector3Double firstCentroidMeters = field->centroidsMeters[first];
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
            const world::Vector3Double forceOnFirstNewtons =
                world::scaleVector(sample.accelerationMetersPerSecondSquared, firstMassKilograms);
            if (!world::finitePosition(forceOnFirstNewtons)) {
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
        const world::Vector3Double forceNewtons{world::combined(accumulators[point].forceX),
                                                world::combined(accumulators[point].forceY),
                                                world::combined(accumulators[point].forceZ)};
        const world::Vector3Double meanAccelerationMetersPerSecondSquared =
            world::scaleVector(forceNewtons, 1.0 / field->massesKilograms[point]);
        if (!world::finitePosition(forceNewtons) || !world::finitePosition(meanAccelerationMetersPerSecondSquared)) {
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

std::expected<GravityMechanics, GravityMechanicsError> computeBarnesHutMechanics(
    const GravityView& field, std::span<const double> selfEnergiesJoules, std::stop_token cancellation) {
    const std::size_t count = field->massesKilograms.size();
    std::vector<VolumeGravity> volumes;
    volumes.reserve(count);
    world::CompensatedSum potentialEnergy;

    for (std::size_t point = 0; point < count; ++point) {
        if (cancellation.stop_requested()) {
            return std::unexpected(GravityMechanicsError{"Gravity integration cancelled"});
        }
        const auto sample =
            evaluateTreeSample(*field, field->centroidsMeters[point], field->equivalentRadiiMeters[point], point);
        if (!sample) {
            return std::unexpected(GravityMechanicsError{sample.error(), point});
        }
        const double massKilograms = field->massesKilograms[point];
        const world::Vector3Double meanAccelerationMetersPerSecondSquared = sample->accelerationMetersPerSecondSquared;
        const world::Vector3Double forceNewtons =
            world::scaleVector(meanAccelerationMetersPerSecondSquared, massKilograms);
        const double halfMutualEnergyJoules = 0.5 * (massKilograms * sample->potentialJoulesPerKilogram);
        if (!world::finitePosition(forceNewtons) || !world::finitePosition(meanAccelerationMetersPerSecondSquared) ||
            !std::isfinite(halfMutualEnergyJoules) || !(halfMutualEnergyJoules < 0.0)) {
            return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy", point});
        }
        world::accumulate(potentialEnergy, selfEnergiesJoules[point]);
        world::accumulate(potentialEnergy, halfMutualEnergyJoules);
        volumes.push_back(VolumeGravity{field->centroidsMeters[point],
                                        meanAccelerationMetersPerSecondSquared,
                                        forceNewtons,
                                        {0.0, 0.0, 0.0},
                                        selfEnergiesJoules[point]});
    }

    const double totalPotentialEnergyJoules = world::combined(potentialEnergy);
    if (!std::isfinite(totalPotentialEnergyJoules) || !(totalPotentialEnergyJoules < 0.0)) {
        return std::unexpected(GravityMechanicsError{"Unrepresentable total gravitational energy"});
    }
    return GravityMechanics{field, std::move(volumes), totalPotentialEnergyJoules};
}
} // namespace

std::expected<GravityMechanics, GravityMechanicsError> gravityMechanicsWithDiagnostics(
    const GravityView& field, std::stop_token cancellation) try {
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
    return computeBarnesHutMechanics(field, selfEnergiesJoules, std::move(cancellation));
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
