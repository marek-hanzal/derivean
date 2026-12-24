#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-relief/schema/OceanAndSeaIceSurfaceDecomposition.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Accumulates authoritative planetary ocean wind-wave state from one wet water cell during patch population.
void accumulatePatchOceanWaveForcingSample(
    const surfaceExplorer::OceanAndSeaIceSurfaceDecomposition& oceanDecomposition,
    PatchOceanWaveForcingState& accumulatorInOut, std::uint32_t& waveSampleCountInOut) noexcept;

// Finalizes accumulated wet-cell ocean wave parameters into a normalized per-patch forcing state.
void finalizePatchOceanWaveForcingState(PatchOceanWaveForcingState& stateInOut, std::uint32_t waveSampleCount) noexcept;

// Evaluates bounded dispersive ocean wave elevation delta [m] and sphere-tangent propagation flux [m] for one wet
// Water cell at elapsedSeconds using resolved grid filter width max(1.25 * cellSpacingMeters, 0.25).
[[nodiscard]] bool evaluateBoundedPatchOceanWaveCellSample(const LocalSurfaceFlowPatch& patch,
                                                           const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                           std::size_t cellIndex, double elapsedSeconds,
                                                           double& boundedElevationMetersOut,
                                                           glm::dvec3& boundedWaveFluxWorldMetersOut) noexcept;

// Evaluates the Flather (1976) / Blayo & Debreu (2005) incoming dispersive ocean wave surface elevation [m] and
// outward normal unit discharge [m^2/s] at a wet open-boundary rim cell for elapsedSeconds > 0. Uses smoothRamp = 1.0
// when patch.initializedWithAmbientOceanWaves is true for exact phase and flux continuity from t = 0+.
void evaluateOpenBoundaryOceanWaveCharacteristic(const LocalSurfaceFlowPatch& patch,
                                                 const simulation::surfaceFlow::SurfaceFlowCellState& cell,
                                                 std::size_t cellIndex, std::uint32_t row, std::uint32_t column,
                                                 std::uint8_t openSidesMask, double elapsedSeconds,
                                                 double waveCelerityMetersPerSecond, double& waveElevationMetersOut,
                                                 double& waveOutwardDischargeSquareMetersPerSecondOut) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
