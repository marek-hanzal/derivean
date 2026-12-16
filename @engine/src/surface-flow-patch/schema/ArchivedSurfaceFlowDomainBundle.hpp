#pragma once

#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <map>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Lossless archived snapshot of all evolved tiles, seam discharges, and seam flux histories belonging to one
// canonical coupled fluid domain, passed to private background catch-up without sharing store references.
struct ArchivedSurfaceFlowDomainBundle {
    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> archivedTiles{};
    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> seamEdgeDischargesSquareMetersPerSecond{};
    std::map<WorldSurfaceFlowSeamKey, std::vector<SurfaceFlowSeamFluxRecord>> seamFluxHistories{};
};

} // namespace derivean::engine::surfaceFlowPatch
