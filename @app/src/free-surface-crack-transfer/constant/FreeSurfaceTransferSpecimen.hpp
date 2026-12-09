#pragma once

#include "free-surface-crack-growth/constant/FreeSurfaceCrackSpecimen.hpp"

#include <numeric>

namespace derivean::application {

// Two cells east of the first flaw. The second depth sits midway between its two critical depths in the ten-minute fixture.
// Both roots include both flaws' elastic compliance. See docs/architecture.md for the two reference states.
inline constexpr simulation::floatingCrackGrowth::FloatingCrackSpecimen freeSurfaceTransferSpecimen{
    .cell = freeSurfaceCrackSpecimen.cell + 2,
    .startingDepthFraction = std::midpoint(0.412654642585245, 0.412631831578146),
    .toughnessPascalRootMeters = freeSurfaceCrackSpecimen.toughnessPascalRootMeters,
};

} // namespace derivean::application
