#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "surface-chunk-cache/fn/BakePlanetarySurfaceChunk.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <unordered_map>
#include <vector>

namespace derivean::application::test {

// Verifies Milestone 1B contracts end-to-end:
//   1. Radial 3D-distance quadtree with 25% split/merge hysteresis and strict 2:1 balance (zero hill-collapse jitter).
//   2. Post-resolution LRU eviction order & single-leaf top-down fallback isolation (only the immediate 8 m parent
//      falls back, with non-zero post-fallback 2:1 edge stitch flags and zero sky holes).
//   3. Zero GPU arena slot churn / zero full rebuilds when edge flags flip on warm heightfield chunks.
//   4. Marginal trace sea-ice concentration (< 0.12) stays on Pass 2 instead of flipping a 32 m chunk to Pass 1.
[[nodiscard]] inline bool verifySurfaceStreamingStabilityAndZeroArenaChurn(
    render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine::surfaceExplorer;
    using namespace render::world;
    constexpr double planetRadiusMeters = 6'371'000.0;

    // 1. Radial 3D quadtree + 25% split/merge hysteresis + strict 2:1 balance.
    const auto verifyStrictTwoToOneBalance = [](const SurfaceChunkStream& stream) noexcept {
        std::unordered_map<SurfaceChunkCacheKey, SurfaceChunk, SurfaceChunkCacheKeyHash> chunkLookup;
        chunkLookup.reserve(stream.chunks.size());
        for (const SurfaceChunk& chunk : stream.chunks) {
            chunkLookup.emplace(SurfaceChunkCacheKey{chunk.westMeters, chunk.northMeters, chunk.edgeMeters, 0U}, chunk);
        }
        constexpr int extentMeters = outerSurfaceChartExtentMeters;
        for (const SurfaceChunk& chunk : stream.chunks) {
            const int halfEdge = chunk.edgeMeters / 2;
            const std::array<std::pair<int, int>, 4U> probes{{
                {chunk.westMeters - 1, chunk.northMeters + halfEdge},
                {chunk.westMeters + chunk.edgeMeters, chunk.northMeters + halfEdge},
                {chunk.westMeters + halfEdge, chunk.northMeters - 1},
                {chunk.westMeters + halfEdge, chunk.northMeters + chunk.edgeMeters},
            }};
            for (const auto& [probeEast, probeNorth] : probes) {
                if (probeEast < -extentMeters || probeEast >= extentMeters || probeNorth < -extentMeters ||
                    probeNorth >= extentMeters) {
                    continue;
                }
                for (int forbiddenEdge = chunk.edgeMeters * 4; forbiddenEdge <= maximumSurfaceChunkEdgeMeters;
                     forbiddenEdge *= 2) {
                    const SurfaceChunkCacheKey key = makeCoarseAncestorChunkKey(probeEast, probeNorth, forbiddenEdge);
                    if (chunkLookup.contains(key)) {
                        return false;
                    }
                }
            }
        }
        return true;
    };

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, {0.0, 0.0}, 50.0);
    const auto countFourMeterChunks = [](const SurfaceChunkStream& targetStream) noexcept {
        return static_cast<std::size_t>(std::ranges::count_if(targetStream.chunks, [](const SurfaceChunk& chunk) {
            return chunk.edgeMeters == smallestSurfaceChunkMeters;
        }));
    };
    const std::size_t fourMeterCountAtFiftyMeters = countFourMeterChunks(stream);
    const bool balancedAtFiftyMeters = verifyStrictTwoToOneBalance(stream);

    // Climbing past R_split(8) = 64 m to 65 m keeps 100% of split 4 m chunks (sqrt(39.95^2 + 65^2) = 76.3 m < 80 m);
    // climbing to 72 m merges only the outermost rim radially (never collapsing all 4 m chunks at once!).
    updateSurfaceChunkStream(stream, {0.0, 0.0}, 65.0);
    const std::size_t fourMeterCountAtSixtyFiveMeters = countFourMeterChunks(stream);
    const bool balancedAtSixtyFiveMeters = verifyStrictTwoToOneBalance(stream);

    updateSurfaceChunkStream(stream, {0.0, 0.0}, 72.0);
    const std::size_t fourMeterCountInDeadband = countFourMeterChunks(stream);
    const bool balancedInDeadband = verifyStrictTwoToOneBalance(stream);

    // Climbing past 80 m (1.25 * 64 m) must cleanly merge 4 m chunks into 8 m.
    updateSurfaceChunkStream(stream, {0.0, 0.0}, 85.0);
    const std::size_t fourMeterCountAboveMerge = countFourMeterChunks(stream);
    const bool balancedAboveMerge = verifyStrictTwoToOneBalance(stream);

    // Oscillating horizontally across the old 4.0 m zero-hysteresis snap line must cause zero quadtree churn.
    SurfaceChunkStream hoverStream{};
    updateSurfaceChunkStream(hoverStream, {3.8, 0.0}, 10.0);
    const std::vector<SurfaceChunk> baselineHoverChunks = hoverStream.chunks;
    updateSurfaceChunkStream(hoverStream, {4.2, 0.0}, 10.0);
    const bool zeroSnapLineJitter = (hoverStream.chunks.size() == baselineHoverChunks.size());

    const bool radialQuadtreeHysteresisPassed =
        balancedAtFiftyMeters && balancedAtSixtyFiveMeters && balancedInDeadband && balancedAboveMerge &&
        fourMeterCountAtFiftyMeters > 0U && fourMeterCountAtSixtyFiveMeters == fourMeterCountAtFiftyMeters &&
        fourMeterCountInDeadband > (fourMeterCountAtFiftyMeters / 2U) &&
        fourMeterCountInDeadband < fourMeterCountAtFiftyMeters && fourMeterCountAboveMerge == 0U && zeroSnapLineJitter;

    // 2. Top-down single-leaf fallback isolation + post-fallback 2:1 edge stitch flags (no 64 m / 128 m wipeout!).
    SurfaceChunkGeometryMap fallbackMap{};
    fallbackMap[SurfaceChunkCacheKey{0, 0, 128, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackMap[SurfaceChunkCacheKey{0, 0, 64, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackMap[SurfaceChunkCacheKey{0, 0, 32, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackMap[SurfaceChunkCacheKey{0, 0, 16, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackMap[SurfaceChunkCacheKey{0, 0, 8, 0U}] = CachedSurfaceChunkGeometry{};
    std::vector<glm::vec4> sixteenMeterTileLeaves;
    for (int northMeters = 0; northMeters < 16; northMeters += 4) {
        for (int westMeters = 0; westMeters < 16; westMeters += 4) {
            const glm::vec4 leafChunk{static_cast<float>(westMeters), static_cast<float>(northMeters), 4.0f, 0.0f};
            sixteenMeterTileLeaves.push_back(leafChunk);
            if (!(westMeters == 0 && northMeters == 0)) {
                fallbackMap[makeSurfaceChunkCacheKey(leafChunk)] = CachedSurfaceChunkGeometry{};
            }
        }
    }
    std::vector<SurfaceChunkCacheKey> emittedFallbackAncestors;
    std::vector<glm::vec4> emittedCutChunks;
    resolveStaticChunksWithProgressiveFallback(
        sixteenMeterTileLeaves, fallbackMap,
        [&](const SurfaceChunkCacheKey&, CachedSurfaceChunkGeometry& entry, glm::vec4 resolvedChunk) {
            entry.lastUsedFrame = 77U;
            emittedCutChunks.push_back(resolvedChunk);
        },
        &emittedFallbackAncestors, 77U);
    bool eightMeterFallbackHasFineEdges = false;
    bool adjacentFourMeterHasCoarseEdges = false;
    for (const glm::vec4 emitted : emittedCutChunks) {
        const unsigned flags = static_cast<unsigned>(std::lround(emitted.w));
        if (emitted.x == 0.0f && emitted.y == 0.0f && emitted.z == 8.0f) {
            eightMeterFallbackHasFineEdges =
                ((flags >> 4U) & (eastCoarseEdge | southCoarseEdge)) == (eastCoarseEdge | southCoarseEdge);
        }
        if (emitted.x == 8.0f && emitted.y == 0.0f && emitted.z == 4.0f) {
            adjacentFourMeterHasCoarseEdges = (flags & westCoarseEdge) != 0U;
        }
    }
    const bool ancestorsPinnedBeforeEviction =
        fallbackMap.at(SurfaceChunkCacheKey{0, 0, 8, 0U}).lastUsedFrame == 77U &&
        fallbackMap.at(SurfaceChunkCacheKey{0, 0, 16, 0U}).lastUsedFrame == 77U &&
        fallbackMap.at(SurfaceChunkCacheKey{0, 0, 128, 0U}).lastUsedFrame == 77U;
    const bool topDownFallbackIsolationPassed = emittedFallbackAncestors.size() == 1U &&
                                                emittedFallbackAncestors.front().edgeMeters == 8 &&
                                                emittedCutChunks.size() == 13U && eightMeterFallbackHasFineEdges &&
                                                adjacentFourMeterHasCoarseEdges && ancestorsPinnedBeforeEviction;

    // 3. Zero GPU arena slot churn when edge flags flip on warm heightfield chunks.
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, planetRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = grid;
    planetary->planetSeed = 42U;
    planetary->referenceRadiusMeters = planetRadiusMeters;
    planetary->cellElevationsMeters.resize(cellCount);
    planetary->cellColumns.resize(cellCount);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double hillMeters = 120.0 * grid->cellDirections[index].coordinateX;
        planetary->cellElevationsMeters[index] = hillMeters;
        planetary->cellColumns[index] = makeSurfaceVoxelColumn(hillMeters);
    }
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 288.0f);
    planetary->cellMatteAlbedoRgb.assign(cellCount, {0.28f, 0.26f, 0.24f});
    refreshPlanetarySurfaceReliefBounds(*planetary);
    SurfaceRelief hillRelief{};
    hillRelief.reference = makeSurfaceVoxelColumn(0.0);
    hillRelief.planetaryCells = planetary;
    hillRelief.sourceRunIdentity = 109U;
    hillRelief.baseRevision = 1U;
    hillRelief.revision = 1U;

    const SurfaceExplorer explorer = makeTestSurfaceExplorer(true, 18.0, 0.0, -0.35, {0.0, 0.0});
    SurfaceChunkStream gpuStream{};
    updateSurfaceChunkStream(gpuStream, explorer.chartMeters, explorer.altitudeMeters);
    const SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.55, 0.80, 0.22}));
    SpaceSkyTextures skyTextures;
    PlanetSurfaceRenderer renderer;
    bool zeroArenaSlotChurnPassed = false;
    std::uint64_t slotsAfterWarm = 0U;
    std::uint64_t slotsAfterFlip = 0U;
    std::size_t flipUploadedBytes = 0U;
    if (skyTextures.initialize(graphicsDevice) && renderer.initialize(graphicsDevice)) {
        constexpr std::uint32_t widthPixels = 256U;
        constexpr std::uint32_t heightPixels = 160U;
        SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
        PlanetSurfaceDrawOptions drawOptions{};
        drawOptions.daylightEnabled = true;
        drawOptions.exposureAdaptationDeltaSeconds = 0.0f;
        const auto drawFrameWithStream = [&](const SurfaceChunkStream& targetStream) {
            auto image = readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                      [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                          return renderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                               explorer, targetStream, planetRadiusMeters,
                                                               static_cast<float>(widthPixels) /
                                                                   static_cast<float>(heightPixels),
                                                               skyLayout, &hillRelief, drawOptions);
                                      });
            renderer.finishSubmission(static_cast<bool>(image));
            return static_cast<bool>(image);
        };
        const bool firstOk = drawFrameWithStream(gpuStream);
        slotsAfterWarm = renderer.staticArenaTotalAllocatedSlotCount();
        const std::uint64_t rebuildsAfterWarm = renderer.staticArenaTotalFullRebuildCount();

        // Flip coarseEdges/fineEdges across 48 warm chunks without altering any terrain payload.
        SurfaceChunkStream flippedEdgeStream = gpuStream;
        std::size_t flippedCount = 0U;
        for (SurfaceChunk& chunk : flippedEdgeStream.chunks) {
            if (chunk.edgeMeters <= 64 && flippedCount < 48U) {
                chunk.coarseEdges = static_cast<std::uint8_t>(chunk.coarseEdges ^ westCoarseEdge);
                chunk.fineEdges = static_cast<std::uint8_t>(chunk.fineEdges ^ eastCoarseEdge);
                ++flippedCount;
            }
        }
        const bool secondOk = drawFrameWithStream(flippedEdgeStream);
        slotsAfterFlip = renderer.staticArenaTotalAllocatedSlotCount();
        flipUploadedBytes = renderer.lastUploadedGeometryBytes();
        zeroArenaSlotChurnPassed = firstOk && secondOk && slotsAfterWarm > 20U && slotsAfterFlip == slotsAfterWarm &&
                                   renderer.staticArenaTotalFullRebuildCount() == rebuildsAfterWarm &&
                                   renderer.staticArenaEmergencyReclamationCount() == 0U &&
                                   renderer.lastRemeshedStaticChunkCount() == 0U && flipUploadedBytes > 0U &&
                                   flipUploadedBytes < 131'072U;
        renderer.release();
        skyTextures.release();
    }

    // 4. Marginal trace sea-ice tail (0.005 concentration) must NOT flip an entire 32 m chunk from Pass 2 to Pass 1.
    auto traceIcePlanetary = std::make_shared<PlanetarySurfaceRelief>(*planetary);
    traceIcePlanetary->cellElevationsMeters.assign(cellCount, -25.0);
    traceIcePlanetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-25.0));
    traceIcePlanetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 25.0f);
    traceIcePlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, 0.0);
    traceIcePlanetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.005f);
    traceIcePlanetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.10f);
    refreshPlanetarySurfaceReliefBounds(*traceIcePlanetary);
    SurfaceRelief traceIceRelief = hillRelief;
    traceIceRelief.planetaryCells = traceIcePlanetary;
    const glm::vec4 thirtyTwoMeterChunk{0.0f, 0.0f, 32.0f, 0.0f};
    const auto traceSampling = planSurfaceChunkSampling(thirtyTwoMeterChunk, traceIceRelief, *traceIcePlanetary,
                                                        explorer, planetRadiusMeters, true);
    CachedSurfaceChunkGeometry traceIceBaked{};
    bakePlanetarySurfaceChunk(traceIceBaked, traceSampling, traceIceRelief, *traceIcePlanetary, explorer,
                              planetRadiusMeters, true);
    const bool traceSeaIceStaysPassTwo = traceIceBaked.waterSurfaceWords.size() == waterSurfaceChunkDrawWords &&
                                         traceIceBaked.roofKind == SurfaceChunkRoofKind::Heightfield;

    std::printf("[planet-surface-test] streaming-stability radialHysteresis=%d(4m:%zu->%zu->%zu) "
                "topDownFallback=%d(anc=%zu,cut=%zu,stitch=%d/%d,pin=%d) "
                "zeroArenaChurn=%d(slots=%llu->%llu,upload=%zuB) traceIcePass2=%d\n",
                radialQuadtreeHysteresisPassed ? 1 : 0, fourMeterCountAtFiftyMeters, fourMeterCountInDeadband,
                fourMeterCountAboveMerge, topDownFallbackIsolationPassed ? 1 : 0, emittedFallbackAncestors.size(),
                emittedCutChunks.size(), eightMeterFallbackHasFineEdges ? 1 : 0,
                adjacentFourMeterHasCoarseEdges ? 1 : 0, ancestorsPinnedBeforeEviction ? 1 : 0,
                zeroArenaSlotChurnPassed ? 1 : 0, static_cast<unsigned long long>(slotsAfterWarm),
                static_cast<unsigned long long>(slotsAfterFlip), flipUploadedBytes, traceSeaIceStaysPassTwo ? 1 : 0);
    return radialQuadtreeHysteresisPassed && topDownFallbackIsolationPassed && zeroArenaSlotChurnPassed &&
           traceSeaIceStaysPassTwo;
}

} // namespace derivean::application::test
