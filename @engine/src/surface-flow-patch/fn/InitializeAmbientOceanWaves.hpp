#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/TileBorderAmbientWaveState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamDescriptor.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Flat border index for one cardinal border side and slot inside TileBorderAmbientWaveState.
[[nodiscard]] constexpr std::size_t borderAmbientWaveSlotIndex(TileBorderSide borderSide, std::uint32_t slot,
                                                               std::uint32_t gridSideCells) noexcept {
    return static_cast<std::size_t>(borderSide) * static_cast<std::size_t>(gridSideCells) +
           static_cast<std::size_t>(slot);
}

// Returns true iff state stores complete t = 0 border exposure and unperturbed depth arrays for gridSideCells.
[[nodiscard]] inline bool tileBorderAmbientWaveStateValid(const TileBorderAmbientWaveState& state,
                                                          std::uint32_t gridSideCells) noexcept {
    const std::size_t expectedEntryCount = 4U * static_cast<std::size_t>(gridSideCells);
    return gridSideCells >= 2U && state.gridSideCells == gridSideCells &&
           state.initialBorderWaveExposureFraction.size() == expectedEntryCount &&
           state.initialBorderUnperturbedDepthMeters.size() == expectedEntryCount;
}

// Seeds a newly built Water tile at t = 0 with conservative, capacity-weighted, border-tapered, exposure-masked
// ambient ocean waves and matched C-grid wave discharges while preserving total tile water volume to < 1e-12 m^3
// and leaving dry land, enclosed lagoons, and leeward rock shadows undisturbed.
void initializePatchAmbientOceanWaves(LocalSurfaceFlowPatch& patch);

// Combines a base planetary seam discharge with exposure-masked t = 0 ambient ocean wave discharge across a wet
// coupled seam evaluated on the unperturbed initial border depths.
[[nodiscard]] double combineCoupledSeamAmbientWaveDischarge(
    const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile, std::size_t firstIndex,
    std::size_t secondIndex, float firstBorderExposureFraction, float secondBorderExposureFraction,
    double firstUnperturbedDepthMeters, double secondUnperturbedDepthMeters, glm::dvec3 edgeTangentUnit,
    double baseSeamDischargeSquareMetersPerSecond) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
