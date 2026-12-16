#pragma once

#include "surface-flow-patch/constant/SurfaceFlowPatchSettings.hpp"
#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowTileEntry.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Camera-independent persistent store of non-overlapping world-anchored local surface-flow tiles
// for one committed (sourceRunIdentity, sourceMatterRevision) snapshot session.
// Hot runtime solver tiles are bounded by maximumCachedActiveTiles; evicted active tiles are
// archived losslessly into archivedTiles so zero physical state is ever lost across movement.
struct PersistentSurfaceFlowStore {
    std::uint64_t sourceRunIdentity = 0U;
    std::uint64_t sourceMatterRevision = 0U;
    double sessionElapsedSeconds = 0.0;
    double maximumCatchUpSeconds = defaultLocalFlowMaximumCatchUpSeconds;
    std::size_t maximumCachedActiveTiles = defaultLocalFlowMaximumCachedActiveTiles;
    std::size_t maximumCachedInactiveTiles = defaultLocalFlowMaximumCachedInactiveTiles;
    std::uint64_t nextAccessSequence = 0U;
    std::uint64_t nextPatchRevision = 0U;
    std::uint64_t evictedActiveTileCount = 0U;
    std::optional<WorldSurfaceFlowTileKey> activeTileKey{};
    std::shared_ptr<const simulation::surfaceFlow::SurfaceFlowGraph> sharedGraph{};
    simulation::surfaceFlow::SurfaceFlowWorkspace sharedWorkspace{};
    simulation::surfaceFlow::SurfaceFlowState sharedRollbackState{};
    simulation::surfaceFlow::SurfaceFlowGraph coupledGraphBuffer{};
    simulation::surfaceFlow::SurfaceFlowState coupledStateBuffer{};
    std::map<WorldSurfaceFlowTileKey, PersistentSurfaceFlowTileEntry> tiles{};
    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> archivedTiles{};
    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> seamEdgeDischargesSquareMetersPerSecond{};
};

} // namespace derivean::engine::surfaceFlowPatch
