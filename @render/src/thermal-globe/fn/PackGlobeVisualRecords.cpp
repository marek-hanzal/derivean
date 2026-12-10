#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"

#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"

namespace derivean::render::world {

void packGlobeCellVisualRecords(const PlanetSurfaceMap& regionalMap,
                                engine::camera::OrbitalDiagnosticOverlayMode mapMode, bool showVectorOverlay,
                                std::vector<GlobeCellVisualRecord>& recordsOut) {
    if (regionalMap.grid == nullptr) {
        recordsOut.clear();
        return;
    }
    const std::size_t cellCount = regionalMap.grid->totalCellCount;
    const auto* selectedLayer = selectPlanetSurfaceMapLayer(regionalMap, mapMode);
    const auto& sourceColors = selectedLayer != nullptr ? selectedLayer->colors : regionalMap.emissionColors;
    const bool hasVectors = showVectorOverlay && regionalMap.tangentVectorsAndStrengths.size() == cellCount;

    recordsOut.resize(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const glm::vec4 color = cellIndex < sourceColors.size() ? sourceColors[cellIndex] : glm::vec4{0.0f};
        const glm::vec4 vector = hasVectors ? regionalMap.tangentVectorsAndStrengths[cellIndex] : glm::vec4{0.0f};
        recordsOut[cellIndex] = GlobeCellVisualRecord{color, vector};
    }
}

void packGlobeEdgeOverlayRecords(const PlanetSurfaceMap& regionalMap, std::vector<GlobeEdgeOverlayRecord>& recordsOut) {
    if (regionalMap.grid == nullptr ||
        regionalMap.edgeOverlayColorsAndWeights.size() != regionalMap.grid->edges.size()) {
        recordsOut.clear();
        return;
    }
    const std::size_t edgeCount = regionalMap.grid->edges.size();
    recordsOut.resize(edgeCount);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        recordsOut[edgeIndex] = GlobeEdgeOverlayRecord{regionalMap.edgeOverlayColorsAndWeights[edgeIndex]};
    }
}

} // namespace derivean::render::world
