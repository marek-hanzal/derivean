#pragma once

#include "edge-crack-bending/constant/EdgeCrackBendingRange.hpp"
#include "floating-crack-growth/schema/FloatingCrackSpecimen.hpp"
#include "olivine-fracture/constant/OlivineOpeningToughness.hpp"

namespace derivean::application {

// The upper tensile peak at 34.5 m in the existing ten-minute wave. Start halfway through the calibrated depth range.
inline constexpr simulation::floatingCrackGrowth::FloatingCrackSpecimen freeSurfaceCrackSpecimen{
    .cell = 11,
    .startingDepthFraction = 0.5 * simulation::edgeCrackBending::maximumCalibratedCrackDepthFraction,
    .toughnessPascalRootMeters = simulation::olivineFracture::lowerOpeningToughnessPascalRootMeters,
};

} // namespace derivean::application
