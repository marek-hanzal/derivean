#pragma once

#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision {

// Per-node near-surface permeable zone geometry and effective Kozeny-Carman + Snow (1969) conductivities
// resting above the shallowest low-permeability sealing horizon.
struct PorousPermeabilityField {
    std::uint32_t gridSide = 0U;
    std::vector<std::uint8_t> activePermeableMask;
    std::vector<double> sealingBaseElevationMeters;
    std::vector<double> permeableThicknessMeters;
    std::vector<double> effectiveHorizontalConductivityMetersPerSecond;
    std::vector<double> effectiveVerticalConductivityMetersPerSecond;
    std::vector<double> matrixPermeabilitySquareMeters;
    std::vector<double> fracturePermeabilitySquareMeters;
    std::vector<std::uint32_t> exposedHorizonIndices;
};

} // namespace derivean::engine::mesoscaleIncision
