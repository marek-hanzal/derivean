#pragma once

#include "edge-crack-tension/constant/EdgeCrackTensionGeometry.hpp"
#include "olivine-fracture/constant/OlivineOpeningToughness.hpp"

#include <array>

namespace derivean::application::freeSurfaceNeighborEdgeCrack {

// Reuse the midpoint test depth, then compare a flaw that already spans half the solid thickness.
inline constexpr std::array preparedDepthFractions{
    0.5 * simulation::edgeCrackTension::maximumCalibratedCrackDepthFraction,
    0.5,
};
inline constexpr double toughnessPascalRootMeters = simulation::olivineFracture::lowerOpeningToughnessPascalRootMeters;

} // namespace derivean::application::freeSurfaceNeighborEdgeCrack
