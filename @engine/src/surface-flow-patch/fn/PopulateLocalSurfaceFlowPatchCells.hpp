#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/schema/AuthoritativeFlowColumnData.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/fn/SampleAuthoritativeSurfaceElevation.hpp"

#include <cstdint>
#include <stop_token>

namespace derivean::engine::surfaceFlowPatch {

// Resets all runtime geometry, thermodynamics, ledger, and cache buffers on patch to an inactive dry state.
void resetPatchToInactive(LocalSurfaceFlowPatch& patch) noexcept;

// Allocates and populates per-cell authoritative topography, melt depth, thermodynamics, albedo, and open-boundary
// geometry on patch. Returns true when at least one cell exceeds the wetting threshold or when
// allowDryScaffoldInitialization keeps dry-crust geometry ready for emergent melt injection; otherwise resets patch.
[[nodiscard]] bool populateInitialLocalSurfaceFlowPatchCells(
    LocalSurfaceFlowPatch& patch, const planetRun::Snapshot& planetSnapshot,
    const surfaceExplorer::UnifiedAuthoritativeElevationSampler& authoritativeElevation,
    AuthoritativeFlowColumnCache& columnCache, bool isCanonicalWorldTile, double tileStrideMeters,
    double halfExtentMeters, bool allowDryScaffoldInitialization = false, std::stop_token cancellation = {});

} // namespace derivean::engine::surfaceFlowPatch
