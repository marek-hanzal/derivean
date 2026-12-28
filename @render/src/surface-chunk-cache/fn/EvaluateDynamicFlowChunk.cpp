#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"

#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

namespace derivean::render::world {
using namespace engine::surfaceExplorer;

void buildDynamicChunkBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk, const SurfaceRelief& relief,
                           const PlanetarySurfaceRelief* planetary, const LocalSurfaceFlowSnapshot& localFlow,
                           const SurfaceExplorer& explorer, double radiusMeters) {
    baseOutput.chunk = chunk;
    baseOutput.continuousHeightfieldTemplates.clear();
    baseOutput.continuousHeightfieldMagmaVertices.clear();
    baseOutput.staticWaterHeightfieldOpaquePass.reset();
    baseOutput.checkedStaticWaterOpaquePass = false;
    baseOutput.hasAnyBlendedCell = continuousHeightfieldChunkOverlapsFlow(chunk, localFlow, explorer, radiusMeters);
    if (baseOutput.hasAnyBlendedCell &&
        canCacheDynamicContinuousHeightfield(relief, planetary, localFlow, chunk, explorer, radiusMeters)) {
        buildDynamicContinuousHeightfieldBase(baseOutput, chunk, relief, planetary, localFlow, explorer, radiusMeters);
    }
}

void reprojectDynamicChunkBaseForFlowAnchor(CachedDynamicChunkBase& baseInOut,
                                            const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                            double radiusMeters) noexcept {
    if (!baseInOut.continuousHeightfieldTemplates.empty()) {
        reprojectDynamicContinuousHeightfieldBase(baseInOut, localFlow, explorer);
        return;
    }
    baseInOut.hasAnyBlendedCell =
        continuousHeightfieldChunkOverlapsFlow(baseInOut.chunk, localFlow, explorer, radiusMeters);
    baseInOut.hasPatchCellBounds = false;
}

void bakeDynamicFlowChunkFromBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                  const SurfaceRelief& relief, const PlanetarySurfaceRelief* planetary,
                                  const LocalSurfaceFlowSnapshot& localFlow, const SurfaceExplorer& explorer,
                                  double radiusMeters, bool hasActiveWater, bool omitCachedStaticOpaquePass) {
    if (!base.continuousHeightfieldTemplates.empty()) {
        bakeDynamicContinuousHeightfieldFromBase(output, base, localFlow, hasActiveWater, planetary, radiusMeters,
                                                 omitCachedStaticOpaquePass);
        return;
    }
    if (planetary != nullptr) {
        const bool chunkCanHaveLiquidWater = localFlow.fluidKind == SurfaceFlowFluidKind::Water
                                                 ? hasActiveWater
                                                 : planetary->hasAuthoritativeSurfaceWater;
        const bool separateTranslucentWater =
            chunkCanHaveLiquidWater && base.chunk.z <= maximumTranslucentWaterChunkMeters;
        bakeContinuousHeightfieldChunk(output, base.chunk, invalidDelaunayTriangleHint, relief, *planetary, explorer,
                                       radiusMeters, true, nullptr, separateTranslucentWater);
        return;
    }
    CachedDynamicChunkBase fallbackBase{};
    fallbackBase.chunk = base.chunk;
    buildDynamicContinuousHeightfieldBase(fallbackBase, base.chunk, relief, nullptr, localFlow, explorer, radiusMeters);
    bakeDynamicContinuousHeightfieldFromBase(output, fallbackBase, localFlow, hasActiveWater, nullptr, radiusMeters,
                                             false);
}

} // namespace derivean::render::world
