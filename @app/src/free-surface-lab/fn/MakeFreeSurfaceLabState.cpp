#include "free-surface-lab/fn/MakeFreeSurfaceLabState.hpp"

#include "free-surface-lab/constant/FreeSurfaceLabFixture.hpp"

#include <algorithm>
#include <numeric>

namespace derivean::application::freeSurfaceLab {

simulation::freeSurfaceChannel::FreeSurfaceChannelState makeFreeSurfaceLabState(bool flatStart) {
    simulation::freeSurfaceChannel::FreeSurfaceChannelState state{
        std::vector<double>(channelCellCount), std::vector<double>(channelCellCount - 1)};
    if (flatStart) return state;
    std::vector<double> profile(channelCellCount);
    for (std::size_t cell = 0; cell < profile.size(); ++cell) {
        const double centerMeters = (static_cast<double>(cell) + 0.5) * channelGeometry.cellLengthMeters - channelHalfLengthMeters;
        const double relativeDistance = centerMeters / crestHalfWidthMeters;
        const double shape = std::max(0.0, 1.0 - relativeDistance * relativeDistance);
        profile[cell] = shape * shape;
    }
    // Redistribute the same initial inventory and release from rest.
    const double mean = std::accumulate(profile.begin(), profile.end(), 0.0) / static_cast<double>(profile.size());
    const double scale = crestDisplacementMeters / (*std::ranges::max_element(profile) - mean);
    for (std::size_t cell = 0; cell < profile.size(); ++cell) {
        state.cellSurfaceOffsetsMeters[cell] += scale * (profile[cell] - mean);
    }
    return state;
}

} // namespace derivean::application::freeSurfaceLab
