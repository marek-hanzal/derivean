#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include <cmath>

namespace derivean::engine::planetInterval {
namespace {
std::optional<CornerDisplacement> maximumDisplacement(const world::MaterialFields& before,
                                                      const world::MaterialFields& after) {
    // S10 preserves material and corner order during motion. Refinement can replace an owner
    // and reuse its index. Without a retained correspondence its displacement is unknown.
    if (before.extents.size() != after.extents.size() || before.componentOffsets != after.componentOffsets ||
        before.components != after.components) {
        return std::nullopt;
    }
    std::optional<CornerDisplacement> maximum;
    for (std::size_t point = 0; point < before.extents.size(); ++point) {
        const auto& start = before.extents[point].cornersMeters;
        const auto& end = after.extents[point].cornersMeters;
        for (std::size_t corner = 0; corner < start.size(); ++corner) {
            const auto displacement = world::subtractVectors(end[corner], start[corner]);
            const auto distance =
                std::hypot(displacement.coordinateX, displacement.coordinateY, displacement.coordinateZ);
            if (!std::isfinite(distance)) {
                return std::nullopt;
            }
            if (!maximum || distance > maximum->distanceMeters) {
                maximum = CornerDisplacement{point, corner, start[corner], end[corner], distance};
            }
        }
    }
    return maximum;
}
} // namespace

void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             const execution::ExecutionCounts& counts, std::optional<double> remapAllowanceJoules,
                             const world::MaterialFields* motionStart) noexcept try {
    const auto& original = *before.sample->matter->fields;
    const auto& candidate = *after.sample->matter->fields;
    auto& interval = after.lastInterval.emplace(
        planetRun::describeRevision(before), planetRun::describeRevision(after), counts, original.extents.size(),
        candidate.extents.size(), compareMaterialEndpoints(original, candidate),
        after.mechanics.potentialEnergyJoules - before.mechanics.potentialEnergyJoules, remapAllowanceJoules);
    if (counts.refinedParents == 0 && counts.spatialRepairs == 0) {
        motionStart = &original;
    }
    if (motionStart && motionStart->revision == original.revision) {
        interval.maximumCornerDisplacement = maximumDisplacement(*motionStart, candidate);
    }
    if (before.reference.fields == before.sample->matter->fields &&
        after.reference.fields == after.sample->matter->fields) {
        const auto shift =
            world::subtractVectors(after.reference.centerOfMassMeters, before.reference.centerOfMassMeters);
        if (world::finitePosition(shift)) {
            interval.centerOfMassDisplacementMeters = shift;
        }
    }
} catch (...) {
    after.lastInterval.reset();
}
} // namespace derivean::engine::planetInterval
