#pragma once

#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Evaluates strictly cardinal-face-blocked 5-ray Hasselmann (1980) 2D upwind finite-volume directional wave-energy
// sheltering (Booij, Ris & Holthuijsen 1999; Holthuijsen 2007 Ch. 7) followed by 2 wet-only Neumann Jacobi diffraction
// passes. Mathematically immune to diagonal leakage across 1-cell 45-degree rock barriers.
void computeCardinalWaveExposureField(std::uint32_t gridSideCells,
                                      const std::vector<std::uint8_t>& connectedToOpenOcean, bool hasWaveDirection,
                                      double projectedEast, double projectedSouth, std::vector<float>& exposureOut);

// Computes authoritative per-cell open-ocean wave exposure (4-neighbor perimeter connectivity flood-fill + strictly
// cardinal-blocked 5-ray upwind wave-energy sheltering + wet-only Neumann diffraction) on a published Water snapshot,
// setting snapshotInOut.carriesObstacleAwareWaves = true. Preserves authoritative persistent SWE breaking foam when
// preservePrecomputedBreakingFoam is true; otherwise computes instantaneous wet-only slope breaking foam fallback.
void computeSnapshotWaveExposureAndFoam(const PatchOceanWaveForcingState& oceanWaveForcing,
                                        surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut,
                                        bool preservePrecomputedBreakingFoam = false);

} // namespace derivean::engine::surfaceFlowPatch
