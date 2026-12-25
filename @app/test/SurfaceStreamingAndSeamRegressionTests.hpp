#pragma once

#include "SurfaceLightingFixtures.hpp"

#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/EvaluateHeightfieldChunkVertex.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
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
        const bool firstFrameRendered = drawFrameWithStream(gpuStream);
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
        const bool secondFrameRendered = drawFrameWithStream(flippedEdgeStream);
        slotsAfterFlip = renderer.staticArenaTotalAllocatedSlotCount();
        flipUploadedBytes = renderer.lastUploadedGeometryBytes();
        zeroArenaSlotChurnPassed =
            firstFrameRendered && secondFrameRendered && slotsAfterWarm > 20U && slotsAfterFlip == slotsAfterWarm &&
            renderer.staticArenaTotalFullRebuildCount() == rebuildsAfterWarm &&
            renderer.staticArenaEmergencyReclamationCount() == 0U && renderer.lastRemeshedStaticChunkCount() == 0U &&
            flipUploadedBytes > 0U && flipUploadedBytes < 131'072U;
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

    // 5. Analytic CDLOD finerEdges boundary-agreement verification over (F = 4 m, C = 8 m) at (64, 63.5) and
    //    (64, 63.25) with observer = (0, 0, 0) for BOTH Pass-1 heightfield (van Leer) and Pass-2 water (central).
    const auto evaluateAnalyticBoundaryHeight = [](glm::vec2 chartMeters) noexcept -> float {
        const float eastOffset = chartMeters.x - 64.0f;
        const float southOffset = chartMeters.y - 60.0f;
        return 0.35f * eastOffset + 1.8f * std::sin(0.9f * southOffset) + 0.25f * southOffset * southOffset;
    };
    const auto evaluateSmoothStepScalar = [](float edgeLow, float edgeHigh, float value) noexcept -> float {
        const float normalized = std::clamp((value - edgeLow) / (edgeHigh - edgeLow), 0.0f, 1.0f);
        return normalized * normalized * (3.0f - 2.0f * normalized);
    };
    const auto evaluateChunkMorphFactor = [&](glm::vec2 chartMeters, float chunkEdgeMeters) noexcept -> float {
        const float distanceMeters = glm::length(glm::vec3{chartMeters.x, 0.0f, chartMeters.y});
        const float morphEndMeters = 32.0f + 8.0f * chunkEdgeMeters;
        return evaluateSmoothStepScalar(0.68f * morphEndMeters, morphEndMeters, distanceMeters);
    };
    const auto projectChartPoint = [](glm::vec2 chartMeters, float elevationMeters, float radiusMeters) noexcept {
        const glm::vec2 scaled = chartMeters / radiusMeters;
        const float squaredOffset = glm::dot(scaled, scaled);
        const float lengthValue = std::sqrt(1.0f + squaredOffset);
        const glm::vec3 basePoint{chartMeters.x / lengthValue,
                                  -radiusMeters * squaredOffset / (lengthValue * (1.0f + lengthValue)),
                                  chartMeters.y / lengthValue};
        const glm::vec3 outward =
            glm::normalize(glm::vec3{chartMeters.x / radiusMeters, 1.0f, chartMeters.y / radiusMeters});
        return basePoint + outward * elevationMeters;
    };
    const auto evaluateSlopeNormal = [](glm::vec2 chartMeters, float slopeEast, float slopeSouth,
                                        float radiusMeters) noexcept {
        const glm::vec3 outward =
            glm::normalize(glm::vec3{chartMeters.x / radiusMeters, 1.0f, chartMeters.y / radiusMeters});
        const glm::vec3 eastTangent = glm::normalize(glm::vec3{1.0f, 0.0f, 0.0f} - outward * outward.x);
        const glm::vec3 southTangent = glm::normalize(glm::cross(eastTangent, outward));
        return glm::normalize(outward - slopeEast * eastTangent - slopeSouth * southTangent);
    };

    struct BoundaryVertexResult {
        float elevationMeters = 0.0f;
        glm::vec3 pointMeters{0.0f};
        glm::vec3 normalUnit{0.0f, 1.0f, 0.0f};
    };

    const auto evaluateBoundaryGridVertex = [&](glm::vec2 chunkOriginMeters, float chunkEdgeMeters,
                                                unsigned encodedEdgeFlags, glm::vec2 roofGridCoordinates,
                                                bool useWaterCentralNormal) noexcept -> BoundaryVertexResult {
        constexpr int cellsPerSide = cellsPerSurfaceChunkSide;
        constexpr float radiusFloat = static_cast<float>(planetRadiusMeters);
        const float spacingMeters = chunkEdgeMeters / static_cast<float>(cellsPerSide);
        const auto sampleElevation = [&](glm::ivec2 corner) noexcept {
            return evaluateAnalyticBoundaryHeight(chunkOriginMeters + glm::vec2{corner} * spacingMeters);
        };
        const auto sampleCornerNormal = [&](glm::ivec2 corner, float normalMorphWeight) noexcept {
            const float center = sampleElevation(corner);
            const auto evaluateFineNormal = [&]() noexcept {
                const float west = sampleElevation({corner.x - 1, corner.y});
                const float east = sampleElevation({corner.x + 1, corner.y});
                const float north = sampleElevation({corner.x, corner.y - 1});
                const float south = sampleElevation({corner.x, corner.y + 1});
                const float slopeEast = useWaterCentralNormal
                                            ? ((east - west) / (2.0f * spacingMeters))
                                            : evaluateEdgePreservingAxisSlope(west, center, east, 1.0f / spacingMeters);
                const float slopeSouth =
                    useWaterCentralNormal ? ((south - north) / (2.0f * spacingMeters))
                                          : evaluateEdgePreservingAxisSlope(north, center, south, 1.0f / spacingMeters);
                return evaluateSlopeNormal(chunkOriginMeters + glm::vec2{corner} * spacingMeters, slopeEast, slopeSouth,
                                           radiusFloat);
            };
            const auto evaluateCoarseNormal = [&]() noexcept {
                const float west = corner.x >= 2 ? sampleElevation({corner.x - 2, corner.y})
                                                 : (2.0f * sampleElevation({corner.x - 1, corner.y}) - center);
                const float east = corner.x <= cellsPerSide - 2
                                       ? sampleElevation({corner.x + 2, corner.y})
                                       : (2.0f * sampleElevation({corner.x + 1, corner.y}) - center);
                const float north = corner.y >= 2 ? sampleElevation({corner.x, corner.y - 2})
                                                  : (2.0f * sampleElevation({corner.x, corner.y - 1}) - center);
                const float south = corner.y <= cellsPerSide - 2
                                        ? sampleElevation({corner.x, corner.y + 2})
                                        : (2.0f * sampleElevation({corner.x, corner.y + 1}) - center);
                const float slopeEast = useWaterCentralNormal
                                            ? ((east - west) / (4.0f * spacingMeters))
                                            : evaluateEdgePreservingAxisSlope(west, center, east, 0.5f / spacingMeters);
                const float slopeSouth =
                    useWaterCentralNormal ? ((south - north) / (4.0f * spacingMeters))
                                          : evaluateEdgePreservingAxisSlope(north, center, south, 0.5f / spacingMeters);
                return evaluateSlopeNormal(chunkOriginMeters + glm::vec2{corner} * spacingMeters, slopeEast, slopeSouth,
                                           radiusFloat);
            };
            if (normalMorphWeight >= 0.9999f) {
                return evaluateCoarseNormal();
            }
            const glm::vec3 fineNormal = evaluateFineNormal();
            if (normalMorphWeight <= 1.0e-4f) {
                return fineNormal;
            }
            return glm::normalize(glm::mix(fineNormal, evaluateCoarseNormal(), normalMorphWeight));
        };
        const glm::ivec2 gridCorner{static_cast<int>(std::floor(roofGridCoordinates.x)),
                                    static_cast<int>(std::floor(roofGridCoordinates.y))};
        const bool regularCorner = static_cast<float>(gridCorner.x) == roofGridCoordinates.x &&
                                   static_cast<float>(gridCorner.y) == roofGridCoordinates.y;
        const unsigned finerEdges = encodedEdgeFlags >> 4U;
        const auto evaluateStitched = [&](glm::ivec2 firstCorner, glm::ivec2 secondCorner,
                                          float normalMorphWeight) noexcept {
            const float firstElevation = sampleElevation(firstCorner);
            const float secondElevation = sampleElevation(secondCorner);
            const glm::vec3 firstPoint = projectChartPoint(chunkOriginMeters + glm::vec2{firstCorner} * spacingMeters,
                                                           firstElevation, radiusFloat);
            const glm::vec3 secondPoint = projectChartPoint(chunkOriginMeters + glm::vec2{secondCorner} * spacingMeters,
                                                            secondElevation, radiusFloat);
            return BoundaryVertexResult{
                .elevationMeters = 0.5f * (firstElevation + secondElevation),
                .pointMeters = 0.5f * (firstPoint + secondPoint),
                .normalUnit = glm::normalize(sampleCornerNormal(firstCorner, normalMorphWeight) +
                                             sampleCornerNormal(secondCorner, normalMorphWeight)),
            };
        };
        if (!regularCorner) {
            const glm::ivec2 firstCorner = gridCorner;
            const glm::ivec2 secondCorner{gridCorner.x + (roofGridCoordinates.x > gridCorner.x ? 1 : 0),
                                          gridCorner.y + (roofGridCoordinates.y > gridCorner.y ? 1 : 0)};
            return evaluateStitched(firstCorner, secondCorner, 0.0f);
        }
        const bool stitchSouth =
            (gridCorner.y & 1) != 0 && ((gridCorner.x == 0 && (encodedEdgeFlags & 1U) != 0U) ||
                                        (gridCorner.x == cellsPerSide && (encodedEdgeFlags & 2U) != 0U));
        if (stitchSouth) {
            return evaluateStitched({gridCorner.x, gridCorner.y - 1}, {gridCorner.x, gridCorner.y + 1}, 1.0f);
        }
        const bool onFinerEdgeBorder = (gridCorner.x == 0 && (finerEdges & 1U) != 0U) ||
                                       (gridCorner.x == cellsPerSide && (finerEdges & 2U) != 0U) ||
                                       (gridCorner.y == 0 && (finerEdges & 4U) != 0U) ||
                                       (gridCorner.y == cellsPerSide && (finerEdges & 8U) != 0U);
        const float morphFactor =
            onFinerEdgeBorder
                ? 0.0f
                : evaluateChunkMorphFactor(chunkOriginMeters + roofGridCoordinates * spacingMeters, chunkEdgeMeters);
        const float elevation = sampleElevation(gridCorner);
        return BoundaryVertexResult{
            .elevationMeters = elevation,
            .pointMeters =
                projectChartPoint(chunkOriginMeters + glm::vec2{gridCorner} * spacingMeters, elevation, radiusFloat),
            .normalUnit = sampleCornerNormal(gridCorner, morphFactor),
        };
    };
    const float unpinnedCoarseMorphFactor = evaluateChunkMorphFactor({64.0f, 63.5f}, 8.0f);
    const float unpinnedCoarseElevationGap = std::abs(evaluateAnalyticBoundaryHeight({64.0f, 63.5f}) -
                                                      glm::mix(evaluateAnalyticBoundaryHeight({64.0f, 63.5f}),
                                                               0.5f * (evaluateAnalyticBoundaryHeight({64.0f, 63.0f}) +
                                                                       evaluateAnalyticBoundaryHeight({64.0f, 64.0f})),
                                                               unpinnedCoarseMorphFactor));
    const auto boundaryPairMatches = [](const BoundaryVertexResult& first,
                                        const BoundaryVertexResult& second) noexcept {
        return std::abs(first.elevationMeters - second.elevationMeters) < 1.0e-5f &&
               glm::length(first.pointMeters - second.pointMeters) < 1.0e-4f &&
               glm::length(first.normalUnit - second.normalUnit) < 1.0e-5f;
    };
    // Fine chunk F = [60, 64] x [60, 64] (edge 4 m, east coarse edge = 2u); Coarse chunk C = [64, 72] x [56, 64]
    // (edge 8 m, west finer edge = 1u << 4u). v = (64, 63.5) -> F(16, 14) / C(0, 15); v = (64, 63.25) -> F(16, 13) /
    // C(0, 14.5).
    const bool passOneBoundaryAgreementPassed =
        unpinnedCoarseMorphFactor > 0.85f && unpinnedCoarseElevationGap > 0.02f &&
        boundaryPairMatches(
            evaluateBoundaryGridVertex({60.0f, 60.0f}, 4.0f, eastCoarseEdge, {16.0f, 14.0f}, false),
            evaluateBoundaryGridVertex({64.0f, 56.0f}, 8.0f, westCoarseEdge << 4U, {0.0f, 15.0f}, false)) &&
        boundaryPairMatches(
            evaluateBoundaryGridVertex({60.0f, 60.0f}, 4.0f, eastCoarseEdge, {16.0f, 13.0f}, false),
            evaluateBoundaryGridVertex({64.0f, 56.0f}, 8.0f, westCoarseEdge << 4U, {0.0f, 14.5f}, false));
    const bool passTwoBoundaryAgreementPassed =
        boundaryPairMatches(
            evaluateBoundaryGridVertex({60.0f, 60.0f}, 4.0f, eastCoarseEdge, {16.0f, 14.0f}, true),
            evaluateBoundaryGridVertex({64.0f, 56.0f}, 8.0f, westCoarseEdge << 4U, {0.0f, 15.0f}, true)) &&
        boundaryPairMatches(
            evaluateBoundaryGridVertex({60.0f, 60.0f}, 4.0f, eastCoarseEdge, {16.0f, 13.0f}, true),
            evaluateBoundaryGridVertex({64.0f, 56.0f}, 8.0f, westCoarseEdge << 4U, {0.0f, 14.5f}, true));
    const bool continuousGeomorphFinerBorderAgreementPassed =
        passOneBoundaryAgreementPassed && passTwoBoundaryAgreementPassed;

    // 6a. Fallback-vs-fallback 2:1 balance: (0, 0, 128) + (128, 0, 32) fallback with resident (128, 0, 64) promotes
    //     (128, 0, 32) -> (128, 0, 64) with exact 2:1 edge stitching.
    SurfaceChunkGeometryMap fallbackBalanceMap{};
    fallbackBalanceMap[SurfaceChunkCacheKey{0, 0, 128, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackBalanceMap[SurfaceChunkCacheKey{128, 0, 64, 0U}] = CachedSurfaceChunkGeometry{};
    fallbackBalanceMap[SurfaceChunkCacheKey{128, 0, 32, 0U}] = CachedSurfaceChunkGeometry{};
    const std::array<glm::vec4, 2U> fallbackBalanceLeaves{{{0.0f, 0.0f, 16.0f, 0.0f}, {128.0f, 0.0f, 16.0f, 0.0f}}};
    std::vector<SurfaceChunkCacheKey> promotedBalanceAncestors;
    std::vector<glm::vec4> balancedFallbackCut;
    resolveStaticChunksWithProgressiveFallback(
        fallbackBalanceLeaves, fallbackBalanceMap,
        [&](const SurfaceChunkCacheKey&, CachedSurfaceChunkGeometry&, glm::vec4 resolvedChunk) {
            balancedFallbackCut.push_back(resolvedChunk);
        },
        &promotedBalanceAncestors, 0U);
    bool fallbackOneTwentyEightStitched = false;
    bool promotedSixtyFourStitched = false;
    bool staleThirtyTwoEmitted = false;
    for (const glm::vec4 emitted : balancedFallbackCut) {
        const unsigned flags = static_cast<unsigned>(std::lround(emitted.w));
        if (emitted.x == 0.0f && emitted.y == 0.0f && emitted.z == 128.0f) {
            fallbackOneTwentyEightStitched = ((flags >> 4U) & eastCoarseEdge) != 0U;
        } else if (emitted.x == 128.0f && emitted.y == 0.0f && emitted.z == 64.0f) {
            promotedSixtyFourStitched = (flags & westCoarseEdge) != 0U;
        } else if (emitted.z == 32.0f) {
            staleThirtyTwoEmitted = true;
        }
    }
    const bool fallbackVsFallbackBalancePassed = promotedBalanceAncestors.size() == 2U &&
                                                 fallbackOneTwentyEightStitched && promotedSixtyFourStitched &&
                                                 !staleThirtyTwoEmitted;

    // 6b. Static 8 m chunk bordering an active dynamic 16 m chunk preserves coarseEdges when an unrelated distant chunk
    //     falls back, and cover selection inside a 128 m tile overlapping active dynamic flow caps cover <= 32 m.
    SurfaceChunkGeometryMap borderPreservationMap{};
    borderPreservationMap[SurfaceChunkCacheKey{8, 0, 8, 0U}] = CachedSurfaceChunkGeometry{};
    borderPreservationMap[SurfaceChunkCacheKey{256, 0, 16, 0U}] = CachedSurfaceChunkGeometry{};
    const std::array<glm::vec4, 2U> staticChunksWithDistantMiss{
        {{8.0f, 0.0f, 8.0f, static_cast<float>(eastCoarseEdge)}, {256.0f, 0.0f, 8.0f, 0.0f}}};
    const std::array<SurfaceChunkCacheKey, 1U> activeDynamicNeighbors{{SurfaceChunkCacheKey{16, 0, 16, 0U}}};
    std::vector<glm::vec4> borderPreservedCut;
    resolveStaticChunksWithProgressiveFallback(
        staticChunksWithDistantMiss, borderPreservationMap,
        [&](const SurfaceChunkCacheKey&, CachedSurfaceChunkGeometry&, glm::vec4 resolvedChunk) {
            borderPreservedCut.push_back(resolvedChunk);
        },
        nullptr, 0U, activeDynamicNeighbors);
    bool staticDynamicBorderPreserved = false;
    for (const glm::vec4 emitted : borderPreservedCut) {
        if (emitted.x == 8.0f && emitted.y == 0.0f && emitted.z == 8.0f) {
            const unsigned flags = static_cast<unsigned>(std::lround(emitted.w));
            staticDynamicBorderPreserved = (flags & eastCoarseEdge) != 0U;
        }
    }
    SurfaceChunkGeometryMap emptyCoverEntries{};
    const std::array<glm::vec4, 1U> missingDynamicTileSibling{{{64.0f, 0.0f, 16.0f, 0.0f}}};
    const std::array<SurfaceChunkCacheKey, 1U> activeTileDynamicChunk{{SurfaceChunkCacheKey{0, 0, 16, 0U}}};
    std::vector<glm::vec4> dynamicTileCoverChunks;
    std::vector<SurfaceChunkCacheKey> dynamicTileCoverKeys;
    collectMissingCoarseCoverChunks(missingDynamicTileSibling, emptyCoverEntries, {0.0, 0.0}, dynamicTileCoverChunks,
                                    dynamicTileCoverKeys, nullptr, activeTileDynamicChunk);
    const bool dynamicTileCoverCappedPassed =
        dynamicTileCoverKeys.size() == 1U && dynamicTileCoverKeys.front().edgeMeters <= 32;

    // 7. Real alignTerrainChart diagonal panel jump (chartMeters = (9500, 10300) on Earth R = 6,371,000 m) keeps
    //    isChartReanchorIdentityTransition == true.
    SurfaceExplorer diagonalReanchorExplorer = makeTestSurfaceExplorer(true, 18.0, 0.0, -0.35, {0.0, 0.0});
    static_cast<void>(alignTerrainChart(diagonalReanchorExplorer, planetRadiusMeters));
    const SurfaceChunkCacheIdentity beforeDiagonalIdentity =
        makeSurfaceChunkCacheIdentity(diagonalReanchorExplorer, planetRadiusMeters, &hillRelief, 1U);
    diagonalReanchorExplorer.chartMeters = {9500.0, 10300.0};
    const bool reanchoredDiagonally = alignTerrainChart(diagonalReanchorExplorer, planetRadiusMeters);
    const SurfaceChunkCacheIdentity afterDiagonalIdentity =
        makeSurfaceChunkCacheIdentity(diagonalReanchorExplorer, planetRadiusMeters, &hillRelief, 1U);
    const double diagonalShiftMeters =
        std::acos(
            std::clamp(glm::dot(beforeDiagonalIdentity.explorerUp, afterDiagonalIdentity.explorerUp), -1.0, 1.0)) *
        planetRadiusMeters;
    const bool diagonalChartReanchorPassed =
        reanchoredDiagonally && diagonalShiftMeters > 20'000.0 &&
        isChartReanchorIdentityTransition(beforeDiagonalIdentity, afterDiagonalIdentity);

    // 8. Full ancestor pinning: an already-fresh 128 m intermediate (lastUsedFrame == frameCounter) never prevents
    //    emitting its 64 m child from pinning the older 256 m ancestor (lastUsedFrame == 1) to frameCounter.
    SurfaceChunkGeometryMap ancestorPinMap{};
    ancestorPinMap[SurfaceChunkCacheKey{0, 0, 256, 0U}].lastUsedFrame = 1U;
    ancestorPinMap[SurfaceChunkCacheKey{0, 0, 128, 0U}].lastUsedFrame = 99U;
    ancestorPinMap[SurfaceChunkCacheKey{0, 0, 64, 0U}].lastUsedFrame = 1U;
    const std::array<glm::vec4, 1U> childSixtyFourChunk{{{0.0f, 0.0f, 64.0f, 0.0f}}};
    resolveStaticChunksWithProgressiveFallback(
        childSixtyFourChunk, ancestorPinMap,
        [](const SurfaceChunkCacheKey&, CachedSurfaceChunkGeometry& entry, glm::vec4) {
            entry.lastUsedFrame = 99U;
        },
        nullptr, 99U);
    const bool fullAncestorChainPinnedPassed =
        ancestorPinMap.at(SurfaceChunkCacheKey{0, 0, 256, 0U}).lastUsedFrame == 99U;

    // 9. Decoupled dry-shoreline dynamic water chunks: collectActiveDynamicCutKeys must iterate BOTH
    //    resolvedDynamicEntries and resolvedDynamicStaticOpaqueEntries and deduplicate keys so dry-shoreline
    //    chunks (omitOpaqueRoofPass == true && waterSurfaceWords.empty()) are never omitted.
    CachedSurfaceChunkGeometry wetDynamicWaterEntry{};
    wetDynamicWaterEntry.omitOpaqueRoofPass = true;
    wetDynamicWaterEntry.waterSurfaceWords = {{0.0f, 0.0f, 16.0f, 0.0f}};
    CachedSurfaceChunkGeometry wetDynamicStaticSeabedEntry{};
    wetDynamicStaticSeabedEntry.omitOpaqueRoofPass = false;
    wetDynamicStaticSeabedEntry.roofKind = SurfaceChunkRoofKind::Heightfield;
    wetDynamicStaticSeabedEntry.heightfieldRoofWords = {{0.0f, 0.0f, 16.0f, 0.0f}};
    CachedSurfaceChunkGeometry decoupledDryDynamicEntry{};
    decoupledDryDynamicEntry.omitOpaqueRoofPass = true;
    CachedSurfaceChunkGeometry decoupledDryStaticOpaqueEntry{};
    decoupledDryStaticOpaqueEntry.omitOpaqueRoofPass = false;
    decoupledDryStaticOpaqueEntry.roofKind = SurfaceChunkRoofKind::Heightfield;
    decoupledDryStaticOpaqueEntry.heightfieldRoofWords = {{16.0f, 0.0f, 16.0f, 0.0f}};
    const std::array<const CachedSurfaceChunkGeometry*, 2U> dynamicCutEntries{&wetDynamicWaterEntry,
                                                                              &decoupledDryDynamicEntry};
    const std::array<const CachedSurfaceChunkGeometry*, 2U> dynamicStaticOpaqueCutEntries{
        &wetDynamicStaticSeabedEntry, &decoupledDryStaticOpaqueEntry};
    std::vector<SurfaceChunkCacheKey> collectedDynamicCutKeys;
    collectActiveDynamicCutKeys(dynamicCutEntries, dynamicStaticOpaqueCutEntries, collectedDynamicCutKeys);
    const SurfaceChunkCacheKey expectedWetKey{0, 0, 16, 0U};
    const SurfaceChunkCacheKey expectedDecoupledDryKey{16, 0, 16, 0U};
    const bool decoupledDryDynamicCutKeysPassed =
        collectedDynamicCutKeys.size() == 2U &&
        std::ranges::find(collectedDynamicCutKeys, expectedWetKey) != collectedDynamicCutKeys.end() &&
        std::ranges::find(collectedDynamicCutKeys, expectedDecoupledDryKey) != collectedDynamicCutKeys.end();

    std::printf("[planet-surface-test] streaming-stability radialHysteresis=%d(4m:%zu->%zu->%zu) "
                "topDownFallback=%d(anc=%zu,cut=%zu,stitch=%d/%d,pin=%d) "
                "zeroArenaChurn=%d(slots=%llu->%llu,upload=%zuB) traceIcePass2=%d "
                "cdlodBorder=%d fallbackBalance=%d staticDynamicBorder=%d dynamicCoverCap=%d "
                "diagReanchor=%d(shift=%.0fm) fullAncestorPin=%d decoupledDryCut=%d\n",
                radialQuadtreeHysteresisPassed ? 1 : 0, fourMeterCountAtFiftyMeters, fourMeterCountInDeadband,
                fourMeterCountAboveMerge, topDownFallbackIsolationPassed ? 1 : 0, emittedFallbackAncestors.size(),
                emittedCutChunks.size(), eightMeterFallbackHasFineEdges ? 1 : 0,
                adjacentFourMeterHasCoarseEdges ? 1 : 0, ancestorsPinnedBeforeEviction ? 1 : 0,
                zeroArenaSlotChurnPassed ? 1 : 0, static_cast<unsigned long long>(slotsAfterWarm),
                static_cast<unsigned long long>(slotsAfterFlip), flipUploadedBytes, traceSeaIceStaysPassTwo ? 1 : 0,
                continuousGeomorphFinerBorderAgreementPassed ? 1 : 0, fallbackVsFallbackBalancePassed ? 1 : 0,
                staticDynamicBorderPreserved ? 1 : 0, dynamicTileCoverCappedPassed ? 1 : 0,
                diagonalChartReanchorPassed ? 1 : 0, diagonalShiftMeters, fullAncestorChainPinnedPassed ? 1 : 0,
                decoupledDryDynamicCutKeysPassed ? 1 : 0);
    return radialQuadtreeHysteresisPassed && topDownFallbackIsolationPassed && zeroArenaSlotChurnPassed &&
           traceSeaIceStaysPassTwo && continuousGeomorphFinerBorderAgreementPassed && fallbackVsFallbackBalancePassed &&
           staticDynamicBorderPreserved && dynamicTileCoverCappedPassed && diagonalChartReanchorPassed &&
           fullAncestorChainPinnedPassed && decoupledDryDynamicCutKeysPassed;
}

} // namespace derivean::application::test
