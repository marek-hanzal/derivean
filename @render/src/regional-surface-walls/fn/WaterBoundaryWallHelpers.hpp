#pragma once

#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/AppendRegionalSurfaceWall.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

[[nodiscard]] inline float readSurfaceCellPackedAlbedoWord(const SampledSurfaceCell& cell) noexcept {
    return cell.packedMatteAlbedo != 0.0f ? cell.packedMatteAlbedo
                                          : packSurfaceMatteAlbedoToSafeFloat(cell.matteAlbedoRgb, 0.0f, false,
                                                                              cell.opticalProperties.snowIceCover);
}

[[nodiscard]] inline bool isSurfaceCellContinuousLiquidWater(const SampledSurfaceCell& cell) noexcept {
    return isPackedSurfaceContinuousLiquidWaterMesh(readSurfaceCellPackedAlbedoWord(cell));
}

// Extends solid rock and floating sea-ice walls bordering open continuous liquid water beneath both the quantized
// water layer and local continuous wave trough so wave troughs never open a sliver crack under shorelines or floes.
[[nodiscard]] inline std::int32_t computeWaterBoundaryBottomLayer(std::int32_t waterTopLayer,
                                                                  const SurfaceChunkContinuousGrid* continuousGrid,
                                                                  glm::ivec2 firstVertex,
                                                                  glm::ivec2 secondVertex) noexcept {
    std::int32_t extendedBottomLayer = waterTopLayer - 1;
    if (continuousGrid != nullptr) {
        const float minimumCornerMeters = std::min(continuousGrid->readCornerElevationMeters(firstVertex),
                                                   continuousGrid->readCornerElevationMeters(secondVertex));
        const auto cornerBottomLayer = static_cast<std::int32_t>(std::floor(
            (minimumCornerMeters - 0.15f) / static_cast<float>(engine::surfaceExplorer::surfaceVoxelHeightMeters)));
        extendedBottomLayer = std::min(extendedBottomLayer, cornerBottomLayer);
    }
    return extendedBottomLayer;
}

// Seals a continuous pure-water roof edge above an adjacent lower solid/foamy cell using the exact continuous corner
// elevations so zero quantized stair wall protrudes above the smooth water surface.
inline bool tryEmitSlopedPureWaterBoundaryWall(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                               glm::ivec2 firstVertex, glm::ivec2 secondVertex, bool reverseEndpoints,
                                               const SampledSurfaceCell& rockCell,
                                               const SampledSurfaceCell& neighborCell,
                                               const SurfaceChunkContinuousGrid* continuousGrid) {
    if (continuousGrid == nullptr || !isSurfaceCellContinuousLiquidWater(rockCell) ||
        isSurfaceCellContinuousLiquidWater(neighborCell)) {
        return false;
    }
    const glm::ivec2 startVertex = reverseEndpoints ? secondVertex : firstVertex;
    const glm::ivec2 endVertex = reverseEndpoints ? firstVertex : secondVertex;
    const float startContinuous = continuousGrid->readCornerElevationMeters(startVertex);
    const float endContinuous = continuousGrid->readCornerElevationMeters(endVertex);
    const float solidTopMeters =
        static_cast<float>(neighborCell.column.topLayer * engine::surfaceExplorer::surfaceVoxelHeightMeters);
    if (std::max(startContinuous, endContinuous) > solidTopMeters + 1.0e-3f) {
        const glm::vec4 geomorphWord = continuousGrid->buildWallGeomorphWord(startVertex, endVertex);
        appendSlopedSurfaceWallPacked(destination, chunk, startVertex, endVertex, solidTopMeters, solidTopMeters,
                                      std::max(solidTopMeters, startContinuous),
                                      std::max(solidTopMeters, endContinuous),
                                      packSurfaceTemperatureAndAttributesToSafeFloat(rockCell.surfaceTemperatureKelvin,
                                                                                     rockCell.opticalProperties),
                                      readSurfaceCellPackedAlbedoWord(rockCell), false, &geomorphWord);
    }
    return true;
}

} // namespace derivean::render::world
