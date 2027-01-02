#pragma once

#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/schema/SurfaceFlowFluidKind.hpp"

#include <cstddef>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

struct PreparedNeighborhoodOwnerOverlays {
    bool hasAnyPresentOwner = false;
    surfaceExplorer::SurfaceFlowFluidKind resolvedFluidKind = surfaceExplorer::SurfaceFlowFluidKind::Magma;
    bool anyOwnerHasPersistentBreakingFoam = false;
    bool anyOwnerInitializedWithAmbientWaves = false;
    const LocalSurfaceFlowPatch* referenceWetPatch = nullptr;
    const ArchivedSurfaceFlowTileState* referenceArchivedOwner = nullptr;
    std::span<const std::size_t> ownerOverlayOffsets{};
};

// Resolves all synchronized hot and archived neighbor tiles covering activePatch's neighborhood gather table,
// precomputes their cell overlays once per publish, and rotates Water velocities into activePatch's tangent frame.
[[nodiscard]] PreparedNeighborhoodOwnerOverlays prepareNeighborhoodOwnerOverlays(
    const PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch, core::WorkQueue* workQueue);

} // namespace derivean::engine::surfaceFlowPatch
