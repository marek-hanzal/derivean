#pragma once

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-voxel-box/constant/SurfaceFixtureLayerHeight.hpp"
#include "surface-voxel-box/schema/SurfaceVoxelBox.hpp"

namespace derivean::engine::surfaceExplorer {

[[nodiscard]] inline glm::dvec2 readSurfaceVoxelCellCenterMeters(glm::ivec2 cell) noexcept {
    return (glm::dvec2{cell} + 0.5) / static_cast<double>(surfaceCellsPerMeter);
}

[[nodiscard]] inline SurfaceVoxelBox makeSurfaceVoxelBox(glm::ivec2 minimumCell, glm::ivec2 extentCells,
    double referenceElevationMeters, int baseLayer, int layerCount) noexcept {
    return {glm::dvec2{minimumCell} / static_cast<double>(surfaceCellsPerMeter),
        glm::dvec2{minimumCell + extentCells} / static_cast<double>(surfaceCellsPerMeter),
        referenceElevationMeters + baseLayer * surfaceFixtureLayerHeightMeters,
        referenceElevationMeters + (baseLayer + layerCount) * surfaceFixtureLayerHeightMeters};
}

[[nodiscard]] inline bool footprintContains(const SurfaceVoxelBox& box, glm::dvec2 point) noexcept {
    return point.x >= box.minimumMeters.x && point.x < box.maximumMeters.x &&
        point.y >= box.minimumMeters.y && point.y < box.maximumMeters.y;
}

} // namespace derivean::engine::surfaceExplorer
