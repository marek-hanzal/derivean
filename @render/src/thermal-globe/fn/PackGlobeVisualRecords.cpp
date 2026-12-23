#include "thermal-globe/fn/PackGlobeVisualRecords.hpp"

namespace derivean::render::world {

void packGlobeVisualRecords(const PlanetSurfaceMap& surfaceMap,
                            engine::camera::OrbitalDiagnosticOverlayMode overlayMode,
                            engine::camera::VectorOverlayMode vectorOverlayMode, bool showEdgeOverlay,
                            std::vector<GlobeCellVisualRecord>& cellVisualsOut,
                            std::vector<GlobeEdgeOverlayRecord>& edgeOverlaysOut) {
    const std::size_t cellCount = surfaceMap.grid ? surfaceMap.grid->totalCellCount : 0U;
    cellVisualsOut.resize(cellCount);
    const auto* diagnosticLayer = selectPlanetSurfaceMapLayer(surfaceMap, overlayMode);
    const auto activeVectors = selectPlanetSurfaceMapVectorOverlay(surfaceMap, vectorOverlayMode);
    const bool hasVectors =
        vectorOverlayMode != engine::camera::VectorOverlayMode::None && activeVectors.size() == cellCount;
    const bool useBedrockBathymetryGradients = overlayMode == engine::camera::OrbitalDiagnosticOverlayMode::Elevation &&
                                               surfaceMap.bedrockReliefGradientsAndElevations.size() == cellCount;
    const auto& activeReliefGradients = useBedrockBathymetryGradients ? surfaceMap.bedrockReliefGradientsAndElevations
                                                                      : surfaceMap.surfaceReliefGradientsAndElevations;
    const bool hasReliefGradients = activeReliefGradients.size() == cellCount;

    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        glm::vec4 colorAndScalar{0.12f, 0.12f, 0.12f, 1000.0f};
        if (diagnosticLayer != nullptr && cellIndex < diagnosticLayer->colorsAndScalars.size()) {
            colorAndScalar = diagnosticLayer->colorsAndScalars[cellIndex];
        } else if (cellIndex < surfaceMap.naturalAlbedoAndTemperature.size()) {
            colorAndScalar = surfaceMap.naturalAlbedoAndTemperature[cellIndex];
        }
        cellVisualsOut[cellIndex] = GlobeCellVisualRecord{
            .colorAndScalar = colorAndScalar,
            .tangentVectorAndStrength = hasVectors ? activeVectors[cellIndex] : glm::vec4{0.0f},
            .surfaceElevationGradientAndMeters =
                hasReliefGradients ? activeReliefGradients[cellIndex] : glm::vec4{0.0f},
        };
    }

    const std::size_t edgeCount = surfaceMap.grid ? surfaceMap.grid->edges.size() : 0U;
    if (showEdgeOverlay && edgeCount > 0U && surfaceMap.edgeOverlayColorsAndWeights.size() == edgeCount) {
        edgeOverlaysOut.resize(edgeCount);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            edgeOverlaysOut[edgeIndex] = GlobeEdgeOverlayRecord{surfaceMap.edgeOverlayColorsAndWeights[edgeIndex]};
        }
    } else {
        edgeOverlaysOut.assign(1U, GlobeEdgeOverlayRecord{glm::vec4{0.0f}});
    }
}

} // namespace derivean::render::world
