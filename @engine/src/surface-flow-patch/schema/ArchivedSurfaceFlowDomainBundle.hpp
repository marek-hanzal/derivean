#pragma once

#include "surface-flow-patch/schema/ArchivedSurfaceFlowTileState.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamObligationState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include <map>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Lossless archived snapshot of all evolved tiles, seam discharges, and seam flux histories belonging to one
// canonical coupled fluid domain, passed to private background catch-up without sharing mutable store references.
// Immutable sealed seam-flux pages are shared read-only across domain snapshots with zero record deep copies.
struct ArchivedSurfaceFlowDomainBundle {
    bool enableAstronomicalForcing = true;
    bool initializeWithAmbientOceanWaves = true;
    std::map<WorldSurfaceFlowTileKey, ArchivedSurfaceFlowTileState> archivedTiles{};
    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> seamEdgeDischargesSquareMetersPerSecond{};
    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> seamFluxHistories{};
    SurfaceFlowSeamObligationState seamObligations{};
};

} // namespace derivean::engine::surfaceFlowPatch
