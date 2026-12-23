#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "surface-chunk-cache/schema/DynamicFlowBorderTemplate.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct CachedDynamicChunkBase {
    glm::vec4 chunk{};
    SampledChunkCells baseCells{};
    std::array<DynamicFlowCellTemplate,
               engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide>
        interiorTemplates{};
    std::array<DynamicFlowCellTemplate, heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide>
        cornerTemplates{};
    std::vector<DynamicFlowBorderTemplate> borderTemplates;
    std::vector<DynamicFlowCellTemplate> continuousHeightfieldTemplates;
    std::uint32_t minimumPatchRow = 0U;
    std::uint32_t maximumPatchRow = 0U;
    std::uint32_t minimumPatchColumn = 0U;
    std::uint32_t maximumPatchColumn = 0U;
    bool isContinuousHeightfield = false;
    bool hasAnyBlendedCell = false;
    bool hasAnyOceanWater = false;
    bool hasPatchCellBounds = false;
    bool bakedWithIncandescentLiveBolide = false;
    bool bakedWithIncandescentLiveSeismic = false;
    std::uint64_t projectedFlowAnchorGeneration = 0U;
    std::uint64_t lastUsedFrame = 0U;
};

} // namespace derivean::render::world
