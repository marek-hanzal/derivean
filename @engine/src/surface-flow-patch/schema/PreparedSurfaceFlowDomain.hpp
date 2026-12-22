#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/SurfaceFlowSeamObligationState.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"
#include "surface-flow-patch/service/SurfaceFlowSeamFluxHistory.hpp"

#include <map>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Privately prepared and caught-up canonical coupled fluid domain ready for atomic commit into a store.
struct PreparedSurfaceFlowDomain {
    WorldSurfaceFlowTileKey activeTileKey{};
    std::vector<LocalSurfaceFlowPatch> tiles;
    std::map<WorldSurfaceFlowSeamKey, std::vector<double>> seamEdgeDischargesSquareMetersPerSecond{};
    std::map<WorldSurfaceFlowSeamKey, SurfaceFlowSeamFluxHistoryChannel> seamFluxHistories{};
    SurfaceFlowSeamObligationState seamObligations{};
};

} // namespace derivean::engine::surfaceFlowPatch
