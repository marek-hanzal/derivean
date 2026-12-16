#include "GpuContractTests.hpp"

#include "hdr-bloom/fn/EvaluateHdrBloomPrefilter.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "planet-surface/fn/WarmRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <cmath>
#include <cstdio>
#include <glm/vec4.hpp>
#include <memory>
#include <vector>

namespace derivean::application::test {

bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& /*graphicsDevice*/) {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::regionalCrustCascade;
    using namespace derivean::render::world;

    constexpr double radiusMeters = 6'371'000.0;
    auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        elevations[cellIndex] = 400.0 * grid->cellDirections[cellIndex].coordinateY;
    }

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, true);
    planetary.usesCrustalSurfaceGrid = true;
    planetary.isUniformElevation = false;
    planetary.regionalCascadeCache = std::make_shared<RegionalCrustCascadeCache>();
    planetary.regionalCascadeCache->clear();

    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(planetary)),
        .baseRevision = 1U,
        .revision = 1U,
    };

    SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    explorer.flying = true;
    explorer.altitudeMeters = 2'000.0;
    explorer.lastObservedFlightVelocityMetersPerSecond = {1'086.0, 0.0};

    // Select a chunk well inside the Stage A radius (64 km) while Stage A cache is completely cold.
    const glm::vec4 testChunk{10'240.0f, 0.0f, 1'024.0f, 0.0f};
    const SurfaceChunk streamChunk{10'240, 0, 1'024, 0U, 0U};

    if (hasWarmRegionalCascadeForChunk(*relief.planetaryCells, explorer, radiusMeters, testChunk)) {
        std::fprintf(stderr, "[self-healing] expected cold Stage A cache before warming.\n");
        return false;
    }

    // 1. Cold high-speed bake marks bakedWithNonBlockingFallback == true.
    SurfaceChunkGeometryCache chunkCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&testChunk, 1U}, explorer, radiusMeters, &relief, nullptr,
                                   resolvedEntries, remeshedCount);
    if (remeshedCount != 1U || resolvedEntries.size() != 1U || !resolvedEntries[0U]->bakedWithNonBlockingFallback ||
        resolvedEntries[0U]->roofKind != SurfaceChunkRoofKind::Heightfield) {
        std::fprintf(
            stderr,
            "[self-healing] cold bake did not mark non-blocking fallback heightfield (remeshed=%zu fallback=%d).\n",
            remeshedCount, (!resolvedEntries.empty() && resolvedEntries[0U]->bakedWithNonBlockingFallback) ? 1 : 0);
        return false;
    }

    // 2. Cold high-speed culling bounds stay wide (>= 1,500 m padding) and mark bakedWithNonBlockingFallback == true.
    SurfaceChunkCullingCache cullingCache{};
    cullingCache.frameCounter = 1U;
    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    resolveStreamChunkCullingBounds(std::span<const SurfaceChunk>{&streamChunk, 1U}, radiusMeters, -10'000.0, 10'000.0,
                                    relief.planetaryCells.get(), &explorer, &cullingCache, nullptr, resolvedBounds);
    if (resolvedBounds.size() != 1U || !resolvedBounds[0U].bakedWithNonBlockingFallback) {
        std::fprintf(stderr, "[self-healing] cold culling bounds did not mark non-blocking fallback.\n");
        return false;
    }
    const double coldElevationSpanMeters =
        resolvedBounds[0U].maximumElevationMeters - resolvedBounds[0U].minimumElevationMeters;
    if (coldElevationSpanMeters < 3'000.0) {
        std::fprintf(stderr, "[self-healing] cold fallback culling elevation span too narrow (%.1f m < 3000.0 m).\n",
                     coldElevationSpanMeters);
        return false;
    }

    // 3. Synchronously warm Stage A for the test chunk; cache & culling bounds must self-heal on next frame.
    const auto sourceView = makeRegionalCrustSourceView(*relief.planetaryCells);
    std::vector<core::Vector3Double> warmDirections;
    for (const glm::dvec2 offset : {glm::dvec2{10'240.0, 0.0}, glm::dvec2{11'264.0, 0.0}, glm::dvec2{10'240.0, 1'024.0},
                                    glm::dvec2{11'264.0, 1'024.0}, glm::dvec2{10'752.0, 512.0}}) {
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, offset, radiusMeters);
        warmDirections.push_back({unit.x, unit.y, unit.z});
    }
    warmRegionalCascadeDirections(*relief.planetaryCells->regionalCascadeCache, sourceView, warmDirections, {},
                                  nullptr);
    if (!hasWarmRegionalCascadeForChunk(*relief.planetaryCells, explorer, radiusMeters, testChunk)) {
        std::fprintf(stderr, "[self-healing] Stage A did not report warm after synchronous warm.\n");
        return false;
    }

    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&testChunk, 1U}, explorer, radiusMeters, &relief, nullptr,
                                   resolvedEntries, remeshedCount);
    if (remeshedCount != 1U || resolvedEntries.size() != 1U || resolvedEntries[0U]->bakedWithNonBlockingFallback) {
        std::fprintf(stderr, "[self-healing] chunk cache failed to self-heal once Stage A warmed (remeshed=%zu).\n",
                     remeshedCount);
        return false;
    }

    // Subsequent frame must hit warm cache with 0 remeshes.
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&testChunk, 1U}, explorer, radiusMeters, &relief, nullptr,
                                   resolvedEntries, remeshedCount);
    if (remeshedCount != 0U) {
        std::fprintf(stderr, "[self-healing] healed chunk unexpectedly remeshed again (%zu).\n", remeshedCount);
        return false;
    }

    // Culling bounds must also self-heal once Stage A is warm.
    ++cullingCache.frameCounter;
    resolveStreamChunkCullingBounds(std::span<const SurfaceChunk>{&streamChunk, 1U}, radiusMeters, -10'000.0, 10'000.0,
                                    relief.planetaryCells.get(), &explorer, &cullingCache, nullptr, resolvedBounds);
    if (resolvedBounds.size() != 1U || resolvedBounds[0U].bakedWithNonBlockingFallback) {
        std::fprintf(stderr, "[self-healing] culling bounds failed to self-heal once Stage A warmed.\n");
        return false;
    }

    // 4. Verify @render/src/hdr-bloom prefilter directly: exact 0.0 on matte rock vs subtle glow on 1800 K emission.
    const glm::vec3 sunlitRockBloom = evaluatePhysicalHdrBloomPrefilter(glm::vec3{0.42f, 0.40f, 0.38f});
    const glm::vec3 incandescent1800KelvinExposed = computePhysicalBlackbodyLinearColor(1800.0) * 0.94f;
    const glm::vec3 incandescent1800KelvinBloom =
        evaluatePhysicalHdrBloomPrefilter(incandescent1800KelvinExposed) * hdrBloomIntensity;
    if (sunlitRockBloom != glm::vec3{0.0f} ||
        !(incandescent1800KelvinBloom.r > 0.05f && incandescent1800KelvinBloom.r < 0.35f)) {
        std::fprintf(stderr, "[self-healing] hdr-bloom prefilter verification failed (rock=%.4f hot=%.4f).\n",
                     sunlitRockBloom.r, incandescent1800KelvinBloom.r);
        return false;
    }

    std::printf("  [self-healing] coldSpan=%.1f m -> healedSpan=%.1f m | warmHitRemeshes=%zu | bloom1800K=%.4f\n",
                coldElevationSpanMeters,
                resolvedBounds[0U].maximumElevationMeters - resolvedBounds[0U].minimumElevationMeters, remeshedCount,
                incandescent1800KelvinBloom.r);
    return true;
}

} // namespace derivean::application::test
