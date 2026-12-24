#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/DynamicFlowBorderTemplate.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render::world {

// Cached static Pass 1 opaque seabed geometry for ice-free Water dynamic 4 m voxel chunks.
struct CachedDynamicWaterVoxelOpaquePass {
    SampledChunkCells opaqueSolidCells{};
    std::array<SurfaceChunkBorderLine, 4U> opaqueBorderLines{};
    SurfaceChunkContinuousGrid opaqueContinuousGrid{};
    SurfaceChunkRoofKind roofKind = SurfaceChunkRoofKind::Mixed;
    std::array<glm::vec4, surfaceChunkDrawWords> uniformRoofWords{};
    std::vector<glm::vec4> mixedRoofWords;
    std::vector<glm::vec4> gapWords;
    std::vector<glm::vec4> wallWords;
    bool valid = false;
};

// Cached static Pass 1 opaque seabed geometry and neighbor sea-ice border flags for ice-free Water heightfield chunks.
struct CachedDynamicWaterHeightfieldOpaquePass {
    std::array<float, heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U> seabedElevations{};
    std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U> seabedTemperatures{};
    std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U> seabedAlbedos{};
    std::array<bool, 4U> sideBordersCombinedSeaIce{};
    std::vector<glm::vec4> heightfieldRoofWords;
    bool valid = false;
};

// Cached static planetary molten parameters and multi-scale Voronoi hits for dynamic Magma continuous heightfields.
struct CachedDynamicMagmaHeightfieldVertex {
    engine::surfaceExplorer::CachedMagmaCrustVoronoiHits voronoiHits{};
    float mobileFluidDepthMeters = 0.0f;
    float liquidMassFraction = 0.0f;
    float solidusTemperatureKelvin = 0.0f;
    float liquidusTemperatureKelvin = 0.0f;
    float meltPercolationThreshold = 0.0f;
    bool hasNearbyMoltenFluid = false;
};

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
    std::vector<CachedDynamicMagmaHeightfieldVertex> continuousHeightfieldMagmaVertices;
    std::vector<engine::surfaceExplorer::CachedMagmaCrustVoronoiHits> interiorMagmaVoronoiHits;
    std::vector<engine::surfaceExplorer::CachedMagmaCrustVoronoiHits> cornerMagmaVoronoiHits;
    std::vector<engine::surfaceExplorer::CachedMagmaCrustVoronoiHits> borderMagmaVoronoiHits;
    std::shared_ptr<CachedDynamicWaterVoxelOpaquePass> staticWaterVoxelOpaquePass;
    std::shared_ptr<CachedDynamicWaterHeightfieldOpaquePass> staticWaterHeightfieldOpaquePass;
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
