#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Precomputed per-cell orthographic tangent least-squares geometry and unweighted linear gradient weights.
struct StaticOrthographicCellStencil {
    std::array<std::uint32_t, 6U> edgeIndices{};
    std::array<std::uint32_t, 6U> neighborIndices{};
    std::array<double, 6U> cosineAngles{};
    std::array<double, 6U> displacementEast{};
    std::array<double, 6U> displacementNorth{};
    // Precomputed linear gradient weights for uniform-weight intact cells:
    //   d_E f = sum_s (df_s * weightEast[s]), d_N f = sum_s (df_s * weightNorth[s]).
    std::array<double, 6U> unweightedGradientWeightEast{};
    std::array<double, 6U> unweightedGradientWeightNorth{};
    std::uint8_t neighborCount = 0U;
    std::uint8_t unweightedValid = 0U;
};

} // namespace derivean::simulation::columnTectonics
