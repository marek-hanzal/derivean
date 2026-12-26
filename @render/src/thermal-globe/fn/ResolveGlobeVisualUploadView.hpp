#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "camera/schema/VectorOverlayMode.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"
#include "thermal-globe/schema/GlobeVisualUploadView.hpp"

#include <cstddef>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline GlobeVisualUploadView resolveGlobeVisualUploadView(
    const PlanetSurfaceMap& regionalMap, engine::camera::OrbitalDiagnosticOverlayMode mapMode,
    engine::camera::VectorOverlayMode vectorOverlayMode, bool showEdgeOverlay,
    std::vector<GlobeCellVisualRecord>& scratchCellVisuals, std::vector<GlobeEdgeOverlayRecord>& scratchEdgeOverlays) {
    const std::size_t expectedCellCount = regionalMap.grid ? regionalMap.grid->totalCellCount : 0U;
    const std::size_t edgeCount = regionalMap.grid ? regionalMap.grid->edges.size() : 0U;
    const bool wantsEdgeRecords =
        showEdgeOverlay && edgeCount > 0U && regionalMap.edgeOverlayColorsAndWeights.size() == edgeCount;
    const std::size_t expectedEdgeCount = wantsEdgeRecords ? edgeCount : 1U;
    if (regionalMap.prePackedVisuals != nullptr && regionalMap.prePackedVisuals->overlayMode == mapMode &&
        regionalMap.prePackedVisuals->vectorOverlayMode == vectorOverlayMode &&
        regionalMap.prePackedVisuals->cellVisuals.size() == expectedCellCount &&
        regionalMap.prePackedVisuals->edgeOverlays.size() == expectedEdgeCount &&
        (!wantsEdgeRecords || regionalMap.prePackedVisuals->showEdgeOverlay)) {
        return {
            .cellVisuals = regionalMap.prePackedVisuals->cellVisuals,
            .edgeOverlays = regionalMap.prePackedVisuals->edgeOverlays,
        };
    }
    packGlobeVisualRecords(regionalMap, mapMode, vectorOverlayMode, showEdgeOverlay, scratchCellVisuals,
                           scratchEdgeOverlays);
    return {
        .cellVisuals = scratchCellVisuals,
        .edgeOverlays = scratchEdgeOverlays,
    };
}

} // namespace derivean::render::world
