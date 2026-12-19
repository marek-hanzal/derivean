#include "planet-interval/fn/RecordCommittedInterval.hpp"

#include "planet-interval/fn/CompareMaterialEndpoints.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-run/schema/Snapshot.hpp"

namespace derivean::engine::planetInterval {

void recordCommittedInterval(const planetRun::Snapshot& before, planetRun::Snapshot& after,
                             std::optional<double> remapAllowanceJoules) noexcept try {
    const auto* original = before.columns();
    const auto* candidate = after.columns();
    if (original == nullptr || candidate == nullptr) {
        after.lastInterval.reset();
        return;
    }
    after.lastInterval.emplace(planetRun::describeRevision(before), planetRun::describeRevision(after),
                               static_cast<std::size_t>(original->columnCount()) + 1U,
                               static_cast<std::size_t>(candidate->columnCount()) + 1U,
                               compareMaterialEndpoints(*original, *candidate), 0.0, remapAllowanceJoules);
} catch (...) {
    after.lastInterval.reset();
}

} // namespace derivean::engine::planetInterval
