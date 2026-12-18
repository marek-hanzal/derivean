#include "planet-interval/fn/RecordCommittedInterval.hpp"
#include "matter/fn/MaterialFields.hpp"
#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::planetInterval {

void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             std::optional<double> remapAllowanceJoules) noexcept try {
    const auto& original = *before.sample->matter->fields;
    const auto& candidate = *after.sample->matter->fields;
    after.lastInterval.emplace(
        planetRun::describeRevision(before), planetRun::describeRevision(after), world::cellCount(original),
        world::cellCount(candidate), compareMaterialEndpoints(original, candidate),
        after.mechanics.potentialEnergyJoules - before.mechanics.potentialEnergyJoules, remapAllowanceJoules);
} catch (...) {
    after.lastInterval.reset();
}

} // namespace derivean::engine::planetInterval
