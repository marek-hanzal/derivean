#pragma once

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/PackSurfaceChunkLayerCover.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/DynamicFlowCellTemplate.hpp"
#include "surface-relief/fn/EvaluateMagmaCrustVoronoi.hpp"

#include <array>
#include <cstdint>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::render::world {

// Cached static Pass 1 opaque seabed geometry for ice-free Water continuous heightfield chunks (4..32 m).
struct CachedDynamicWaterHeightfieldOpaquePass {
    std::array<float, heightfieldPaddedVerticesPerSide * heightfieldPaddedVerticesPerSide + 3U> seabedElevations{};
    std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U> seabedTemperatures{};
    std::array<float, heightfieldVerticesPerSide * heightfieldVerticesPerSide + 3U> seabedAlbedos{};
    CachedSurfaceChunkGeometry opaqueGeometry{};
    bool hasPotentialDynamicShoreWetting = false;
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
    glm::vec4 geologicalStructureWord{};
    PackedSurfaceChunkLayerCoverWords chunkLayerCoverWords{};
    // 2x2 tangent-basis rotation mapping SWE patch (east, south) velocity to chart (east, south) velocity:
    // (dot(patchEast, explorer.east), dot(patchSouth, explorer.east),
    //  dot(patchEast, explorer.south), dot(patchSouth, explorer.south)).
    glm::vec4 patchToChartVelocityBasis{1.0f, 0.0f, 0.0f, 1.0f};
    std::vector<DynamicFlowCellTemplate> continuousHeightfieldTemplates;
    std::vector<CachedDynamicMagmaHeightfieldVertex> continuousHeightfieldMagmaVertices;
    std::shared_ptr<CachedDynamicWaterHeightfieldOpaquePass> staticWaterHeightfieldOpaquePass;
    std::uint32_t minimumPatchRow = 0U;
    std::uint32_t maximumPatchRow = 0U;
    std::uint32_t minimumPatchColumn = 0U;
    std::uint32_t maximumPatchColumn = 0U;
    bool hasAnyBlendedCell = false;
    bool hasAnyOceanWater = false;
    bool hasPatchCellBounds = false;
    bool checkedStaticWaterOpaquePass = false;
    bool bakedWithIncandescentLiveBolide = false;
    bool bakedWithIncandescentLiveSeismic = false;
    std::uint64_t projectedFlowAnchorGeneration = 0U;
    std::uint64_t lastUsedFrame = 0U;
};

} // namespace derivean::render::world
