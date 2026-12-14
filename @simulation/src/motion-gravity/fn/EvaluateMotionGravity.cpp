#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include "gravity-tree/fn/Traversal.hpp"
#include "gravity/fn/Gravity.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "motion-gravity-interaction/fn/Interaction.hpp"
#include "motion-gravity-kernel/fn/SourceMoment.hpp"
#include <algorithm>
#include <stdexcept>

namespace derivean::simulation::motion {
namespace {
using gravity::affine::Corners;
using gravity::affine::SourceGeometry;
using AccumulatedCorners = std::array<gravity::tree::VectorSum, 4>;

void accumulateForces(AccumulatedCorners& total, const Corners& forces) {
    for (std::size_t corner = 0; corner < forces.size(); ++corner) {
        gravity::tree::addContribution(total[corner], forces[corner]);
    }
}

bool finish(const SourceGeometry& source, const AccumulatedCorners& total, const Corners& selfForces,
            double massKilograms, gravity::VolumeGravity& volume, Corners& forces) {
    for (std::size_t corner = 0; corner < forces.size(); ++corner) {
        const auto force = gravity::tree::resultant(total[corner]);
        // Internal attraction deforms the element but contributes zero resultant and couple.
        // Sum the mutual loads separately so a much smaller distant force survives.
        forces[corner] = addVectors(force, selfForces[corner]);
        if (!finitePosition(forces[corner])) {
            return false;
        }
        volume.forceNewtons = addVectors(volume.forceNewtons, force);
        volume.torqueAboutCentroidNewtonMeters = addVectors(volume.torqueAboutCentroidNewtonMeters,
                                                            computeCrossProduct(source.cornersMeters[corner], force));
    }
    volume.meanAccelerationMetersPerSecondSquared = scaleVector(volume.forceNewtons, 1 / massKilograms);
    return finitePosition(volume.meanAccelerationMetersPerSecondSquared) && finitePosition(volume.forceNewtons) &&
           finitePosition(volume.torqueAboutCentroidNewtonMeters);
}
} // namespace

std::expected<MotionGravity, MotionError> evaluateMotionGravity(std::shared_ptr<const world::MaterialFields> fields,
                                                                std::stop_token cancellation) try {
    if (cancellation.stop_requested()) {
        return std::unexpected(MotionError{"Motion gravity cancelled"});
    }
    auto field = gravity::assembleGravityField(std::move(fields));
    if (!field) {
        return std::unexpected(MotionError{std::move(field.error())});
    }
    const auto& extents = (*field)->fields->extents;
    const auto count = extents.size();
    MotionGravity result{{*field, std::vector<gravity::VolumeGravity>(count), 0}, std::vector<Corners>(count)};
    auto& volumes = result.mechanics.volumes;
    const auto& masses = (*field)->massesKilograms;
    std::vector<SourceGeometry> sources;
    sources.reserve(count);
    std::vector<AccumulatedCorners> totals(count);
    for (std::size_t point = 0; point < count; ++point) {
        const auto& extent = extents[point];
        const auto center = volumeCentroid(extent);
        volumes[point].centroidMeters = center;
        auto corners = extent.cornersMeters;
        for (auto& corner : corners) {
            corner = subtractVectors(corner, center);
        }
        auto source = gravity::affine::sourceGeometry(corners);
        const double length = *std::ranges::max_element(source.edgeLengthsMeters);
        if (!finitePosition(center) || !std::isnormal(source.volumeCubicMeters) ||
            !(source.volumeCubicMeters > 1e-6 * length * length * length)) {
            return std::unexpected(MotionError{"Unresolved source shape for motion gravity", point});
        }
        sources.push_back(source);
    }

    world::CompensatedSum energy{};
    for (std::size_t first = 0; first < count; ++first) {
        const auto self = selfInteraction(sources[first], masses[first]);
        if (!std::isnormal(self.energyJoules) || self.energyJoules >= 0) {
            return std::unexpected(MotionError{"Unresolved gravitational self energy", first});
        }
        volumes[first].selfEnergyJoules = self.energyJoules;
        accumulate(energy, self.energyJoules);

        for (std::size_t second = first + 1; second < count; ++second) {
            if (cancellation.stop_requested()) {
                return std::unexpected(MotionError{"Motion gravity cancelled", first});
            }
            const auto offset = subtractVectors(volumes[second].centroidMeters, volumes[first].centroidMeters);
            const auto pair = mutualInteraction(sources[first], sources[second], offset, masses[first], masses[second]);
            if (!std::isnormal(pair.energyJoules) || pair.energyJoules >= 0) {
                return std::unexpected(
                    MotionError{"Unresolved gravitational interaction with source " + std::to_string(second), first});
            }
            accumulate(energy, pair.energyJoules);
            accumulateForces(totals[first], pair.firstNewtons);
            accumulateForces(totals[second], pair.secondNewtons);
        }
        if (!finish(sources[first], totals[first], self.firstNewtons, masses[first], volumes[first],
                    result.cornerForcesNewtons[first])) {
            return std::unexpected(MotionError{"Unrepresentable motion gravity force or torque", first});
        }
    }
    result.mechanics.potentialEnergyJoules = combined(energy);
    if (!std::isfinite(result.mechanics.potentialEnergyJoules)) {
        return std::unexpected(MotionError{"Unrepresentable gravitational energy"});
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected(MotionError{"Motion gravity allocation failed"});
} catch (const std::length_error&) {
    return std::unexpected(MotionError{"Motion gravity storage capacity exceeded"});
}
} // namespace derivean::simulation::motion
