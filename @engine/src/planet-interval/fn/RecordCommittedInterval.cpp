#include "planet-interval/fn/RecordCommittedInterval.hpp"

#include "planet-interval/fn/CompareMaterialEndpoints.hpp"

namespace derivean::engine::planetInterval {

std::optional<CommittedInterval> buildCommittedInterval(
    const Revision& before, const Revision& after, std::size_t materialVolumesBefore, std::size_t materialVolumesAfter,
    const simulation::planetColumns::PlanetColumnBalance& beforeBalance,
    const simulation::planetColumns::PlanetColumnBalance& afterBalance) noexcept try {
    return CommittedInterval{
        .before = before,
        .after = after,
        .materialVolumesBefore = materialVolumesBefore,
        .materialVolumesAfter = materialVolumesAfter,
        .endpointBalance = compareMaterialEndpointsFromBalances(beforeBalance, afterBalance),
    };
} catch (...) {
    return std::nullopt;
}

} // namespace derivean::engine::planetInterval
