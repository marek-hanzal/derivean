#pragma once

#include "surface-flow-patch/schema/PatchOceanWaveForcingState.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

namespace derivean::engine::surfaceFlowPatch {

// Computes authoritative per-cell open-ocean wave exposure (4-neighbor perimeter connectivity flood-fill + directional
// upwind rock-barrier occlusion with lateral diffraction) and shallow-water wet-only breaking surf / bore foam on a
// published Water LocalSurfaceFlowSnapshot, setting snapshotInOut.carriesObstacleAwareWaves = true.
void computeSnapshotWaveExposureAndFoam(const PatchOceanWaveForcingState& oceanWaveForcing,
                                        surfaceExplorer::LocalSurfaceFlowSnapshot& snapshotInOut);

} // namespace derivean::engine::surfaceFlowPatch
