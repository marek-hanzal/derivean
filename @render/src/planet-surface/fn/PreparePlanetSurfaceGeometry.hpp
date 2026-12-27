#pragma once

#include "planet-surface/fn/PreparePlanetSurfaceFrame.hpp"
#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/schema/PlanetSurfaceGeometryState.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <chrono>
#include <vector>

namespace derivean::render::world {

// Partitions visible surface chunks between static terrain and active local-flow domains, then resolves cached chunk
// meshes and transition fallback cut keys.
inline void preparePlanetSurfaceGeometry(SurfaceChunkGeometryCache& chunkCache,
                                         PlanetSurfaceGeometryState& geometryState,
                                         const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                         const engine::surfaceExplorer::SurfaceChunkStream& stream, double radiusMeters,
                                         const engine::surfaceExplorer::SurfaceRelief* relief,
                                         double displayTimeSeconds, bool allowProgressiveChunkStreaming,
                                         bool waterRenderingVisible, core::WorkQueue* workQueue,
                                         bool& staticTransitionsUpdatedOut, bool& dynamicChangedOut) {
    using namespace engine::surfaceExplorer;
    const auto remeshStarted = std::chrono::steady_clock::now();
    chunkCache.beginFrame(displayTimeSeconds, allowProgressiveChunkStreaming);
    geometryState.staticChunks.clear();
    geometryState.dynamicCandidates.clear();
    geometryState.resolvedDynamicStaticOpaqueEntries.clear();
    geometryState.resolvedDynamicEntries.clear();
    geometryState.lastRemeshedStaticChunkCount = geometryState.lastRemeshedDynamicChunkCount = 0U;

    const LocalSurfaceFlowSnapshot* activeFlow =
        (relief && relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
         !relief->localFlow->ambientOnly)
            ? relief->localFlow.get()
            : nullptr;
    collectVolumetricStaticCandidateChunks(stream, activeFlow, explorer, radiusMeters,
                                           geometryState.volumetricCandidateChunks);
    dynamicChangedOut = false;
    if (activeFlow == nullptr) {
        geometryState.staticChunks.assign(geometryState.visibleChunks.begin(), geometryState.visibleChunks.end());
    } else {
        partitionVisibleSurfaceChunksByLocalFlow(geometryState.visibleChunks, *activeFlow, explorer, radiusMeters,
                                                 geometryState.staticChunks, geometryState.dynamicCandidates);
        const bool skipDynamicWaterPass =
            !waterRenderingVisible && activeFlow->fluidKind == SurfaceFlowFluidKind::Water;
        chunkCache.resolveDynamicChunks(geometryState.dynamicCandidates, explorer, radiusMeters, *relief, *activeFlow,
                                        workQueue, geometryState.staticFallbackChunks,
                                        geometryState.resolvedDynamicEntries,
                                        geometryState.lastRemeshedDynamicChunkCount, dynamicChangedOut,
                                        &geometryState.resolvedDynamicStaticOpaqueEntries, skipDynamicWaterPass);
        geometryState.staticChunks.insert(geometryState.staticChunks.end(), geometryState.staticFallbackChunks.begin(),
                                          geometryState.staticFallbackChunks.end());
    }

    std::vector<SurfaceChunkCacheKey> activeDynamicCutKeys;
    if (activeFlow != nullptr) {
        collectActiveDynamicCutKeys(geometryState.resolvedDynamicEntries,
                                    geometryState.resolvedDynamicStaticOpaqueEntries, activeDynamicCutKeys);
    }
    staticTransitionsUpdatedOut = false;
    chunkCache.resolveStaticChunks(geometryState.staticChunks, explorer, radiusMeters, relief, workQueue,
                                   geometryState.resolvedStaticEntries, geometryState.lastRemeshedStaticChunkCount,
                                   &staticTransitionsUpdatedOut, activeDynamicCutKeys);
    if (const auto& fallbackAncestors = chunkCache.lastStaticFallbackAncestors(); !fallbackAncestors.empty()) {
        filterEntriesCoveredByStaticFallback(geometryState.resolvedDynamicEntries, fallbackAncestors);
        filterEntriesCoveredByStaticFallback(geometryState.resolvedDynamicStaticOpaqueEntries, fallbackAncestors);
    }
    geometryState.resolvedStaticEntries.insert(geometryState.resolvedStaticEntries.end(),
                                               geometryState.resolvedDynamicStaticOpaqueEntries.begin(),
                                               geometryState.resolvedDynamicStaticOpaqueEntries.end());
    geometryState.lastRemeshMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - remeshStarted).count();
}

} // namespace derivean::render::world
