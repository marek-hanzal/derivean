// Cohesive CPU/Metal contract verification suite (3,206 lines): covers PlanetColumns chunk geometry cache hit stability
// and culling bounds, HDR bloom prefilter separation, alignTerrainChart rebase continuity, symmetric 19x19 ghost-border
// normal continuity, crisp dynamic-flow shoreline separation, live bolide/seismic thermal extinction invalidation, and
// PlanetSurfaceRenderer failed-submission GPU upload recovery.
#include "GpuContractTests.hpp"
#include "SurfaceLightingFixtures.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "hdr-bloom/fn/EvaluateHdrBloomPrefilter.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "planet-surface/fn/SurfaceChunkRevisionHelpers.hpp"
#include "planet-surface/fn/SurfaceGeometryBufferOperations.hpp"
#include "planet-surface/fn/SurfaceStaticGpuArenaOperations.hpp"
#include "regional-surface-geometry/fn/BuildRegionalSurfaceGeometry.hpp"
#include "regional-surface-geometry/fn/EvaluateHeightfieldChunkVertex.hpp"
#include "regional-surface-geometry/fn/PackSurfaceAlbedo.hpp"
#include "regional-surface-geometry/fn/PackSurfaceTemperatureAndAttributes.hpp"
#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BakeDynamicWaterFromStaticBase.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/BuildTranslucentWaterChunkOverlay.hpp"
#include "surface-chunk-cache/fn/EvaluateChunkMagmaCrust.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicFlowPassHelpers.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/EvaluateDynamicMagmaHeightfield.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/ResolveProgressiveSurfaceChunks.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/ComputeSnapshotWaveExposureAndFoam.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeWaterFlowSeaIceOverlay.hpp"
#include "surface-relief/fn/EvaluateCachedMagmaCrust.hpp"
#include "surface-relief/fn/PrepareSurfaceRelief.hpp"
#include "thermodynamics/fn/ComponentLaws.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <memory>
#include <numbers>
#include <unordered_map>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::render::world;

struct HighReliefColumnFixture {
    SurfaceRelief relief{};
    glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    double radiusMeters = 6'371'000.0;
};

[[nodiscard]] HighReliefColumnFixture buildHighReliefColumnFixture() {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, radiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    std::vector<double> elevations(cellCount, -50.0);
    std::vector<double> temperatures(cellCount, 290.0);
    std::vector<glm::vec3> albedos(cellCount, {0.22f, 0.21f, 0.20f});
    std::vector<float> damages(cellCount, 0.50f);

    std::uint32_t peakCellIndex = 0U;
    double bestAlignment = -2.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        elevations[cellIndex] = -50.0 + 350.0 * direction.coordinateY + 220.0 * direction.coordinateX;
        if (direction.coordinateZ > bestAlignment) {
            bestAlignment = direction.coordinateZ;
            peakCellIndex = cellIndex;
        }
    }
    elevations[peakCellIndex] += 4'200.0;
    const auto& peakDirection = grid->cellDirections[peakCellIndex];

    auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    catalog->bombardmentSeed = 42U;
    catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 18.0f);
    catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0f);
    catalog->cellImpactDegradation.assign(cellCount, 0.0f);
    auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, *catalog));

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(
        grid, radiusMeters, elevations, temperatures, albedos, true, damages, 1U, {}, catalog, spatialIndex);

    const glm::dvec3 siteDirection{peakDirection.coordinateX, peakDirection.coordinateY, peakDirection.coordinateZ};
    return HighReliefColumnFixture{
        .relief =
            SurfaceRelief{
                .reference = {},
                .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(planetary)),
                .baseRevision = 1U,
                .revision = 1U,
            },
        .siteDirection = siteDirection,
        .radiusMeters = radiusMeters,
    };
}

struct SharedEdgeAuditMetrics {
    std::size_t sharedEdgeCount = 0U;
    double maximumElevationDifferenceMeters = 0.0;
    double maximumNormalAngleDifferenceDegrees = 0.0;
    double maximumTerrainSlopeDegrees = 0.0;
};

[[nodiscard]] SharedEdgeAuditMetrics measureEqualSizeChunkBorderContinuity(
    std::span<const CachedSurfaceChunkGeometry* const> entries, float radiusMeters) noexcept {
    SharedEdgeAuditMetrics metrics{};
    std::unordered_map<std::uint64_t, const CachedSurfaceChunkGeometry*> lookup;
    lookup.reserve(entries.size() * 2U);
    const auto packOrigin = [](int west, int north) noexcept -> std::uint64_t {
        return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(west)) << 32U) |
               static_cast<std::uint64_t>(static_cast<std::uint32_t>(north));
    };
    for (const CachedSurfaceChunkGeometry* entry : entries) {
        if (entry == nullptr || entry->roofKind != SurfaceChunkRoofKind::Heightfield ||
            entry->heightfieldRoofWords.size() < heightfieldSurfaceChunkDrawWords) {
            continue;
        }
        const glm::vec4 chunk = entry->heightfieldRoofWords[0U];
        lookup.emplace(packOrigin(static_cast<int>(std::lround(chunk.x)), static_cast<int>(std::lround(chunk.y))),
                       entry);
    }

    constexpr int side = static_cast<int>(cellsPerSurfaceChunkSide);
    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    for (const CachedSurfaceChunkGeometry* entry : entries) {
        if (entry == nullptr || entry->roofKind != SurfaceChunkRoofKind::Heightfield ||
            entry->heightfieldRoofWords.size() < heightfieldSurfaceChunkDrawWords) {
            continue;
        }
        const glm::vec4 chunk = entry->heightfieldRoofWords[0U];
        const int west = static_cast<int>(std::lround(chunk.x));
        const int north = static_cast<int>(std::lround(chunk.y));
        const int edge = static_cast<int>(std::lround(chunk.z));

        const auto compareEdge = [&](int neighborWest, int neighborNorth, bool eastNeighbor) noexcept {
            const auto found = lookup.find(packOrigin(neighborWest, neighborNorth));
            if (found == lookup.end()) {
                return;
            }
            const auto* neighbor = found->second;
            ++metrics.sharedEdgeCount;
            for (int step = 0; step <= side; ++step) {
                const glm::ivec2 firstCorner = eastNeighbor ? glm::ivec2{side, step} : glm::ivec2{step, side};
                const glm::ivec2 secondCorner = eastNeighbor ? glm::ivec2{0, step} : glm::ivec2{step, 0};
                const float firstElevation =
                    evaluateBakedHeightfieldElevationMeters(entry->heightfieldRoofWords, firstCorner);
                const float secondElevation =
                    evaluateBakedHeightfieldElevationMeters(neighbor->heightfieldRoofWords, secondCorner);
                metrics.maximumElevationDifferenceMeters =
                    std::max(metrics.maximumElevationDifferenceMeters,
                             static_cast<double>(std::abs(firstElevation - secondElevation)));

                const glm::vec3 firstNormal =
                    evaluateBakedHeightfieldCornerNormal(entry->heightfieldRoofWords, firstCorner, radiusMeters);
                const glm::vec3 secondNormal =
                    evaluateBakedHeightfieldCornerNormal(neighbor->heightfieldRoofWords, secondCorner, radiusMeters);
                const glm::dvec3 firstNormalDouble = glm::normalize(glm::dvec3(firstNormal));
                const glm::dvec3 secondNormalDouble = glm::normalize(glm::dvec3(secondNormal));
                const double angleDegrees = std::atan2(glm::length(glm::cross(firstNormalDouble, secondNormalDouble)),
                                                       glm::dot(firstNormalDouble, secondNormalDouble)) *
                                            degreesPerRadian;
                metrics.maximumNormalAngleDifferenceDegrees =
                    std::max(metrics.maximumNormalAngleDifferenceDegrees, angleDegrees);

                const glm::vec2 chartMeters =
                    glm::vec2{chunk.x, chunk.y} +
                    glm::vec2{firstCorner} * (chunk.z / static_cast<float>(cellsPerSurfaceChunkSide));
                const glm::vec3 outward =
                    glm::normalize(glm::vec3{chartMeters.x / radiusMeters, 1.0f, chartMeters.y / radiusMeters});
                const double slopeDegrees =
                    std::acos(std::clamp(static_cast<double>(glm::dot(firstNormal, outward)), -1.0, 1.0)) *
                    degreesPerRadian;
                metrics.maximumTerrainSlopeDegrees = std::max(metrics.maximumTerrainSlopeDegrees, slopeDegrees);
            }
        };
        compareEdge(west + edge, north, true);
        compareEdge(west, north + edge, false);
    }
    return metrics;
}

[[nodiscard]] bool verifyChartRebaseContinuityAndGhostBorderNormals(HighReliefColumnFixture& fixture) {
    const auto& planetary = *fixture.relief.planetaryCells;
    const double radiusMeters = fixture.radiusMeters;
    SurfaceExplorer baseExplorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(baseExplorer, radiusMeters);
    const glm::uvec2 initialOrigin = baseExplorer.surfaceGridOriginCells;

    // Binary-search exact alignTerrainChart east boundary to <0.1 mm.
    double lowEastMeters = 0.0;
    double highEastMeters = 2.0 * engine::surfaceExplorer::reanchorDistanceMeters;
    for (int iteration = 0; iteration < 32; ++iteration) {
        const double midpoint = 0.5 * (lowEastMeters + highEastMeters);
        SurfaceExplorer probe = baseExplorer;
        probe.chartMeters = {midpoint, 0.0};
        if (alignTerrainChart(probe, radiusMeters) && probe.surfaceGridOriginCells != initialOrigin) {
            highEastMeters = midpoint;
        } else {
            lowEastMeters = midpoint;
        }
    }

    SurfaceExplorer explorerBefore = baseExplorer;
    explorerBefore.chartMeters = {lowEastMeters - 0.001, 0.0};
    explorerBefore.flying = true;
    explorerBefore.altitudeMeters = 1'298.0;
    explorerBefore.yawRadians = 0.5 * std::numbers::pi;
    explorerBefore.pitchRadians = -0.42;

    SurfaceExplorer explorerAfter = explorerBefore;
    explorerAfter.chartMeters = {highEastMeters + 0.001, 0.0};
    if (!alignTerrainChart(explorerAfter, radiusMeters) || explorerAfter.surfaceGridOriginCells == initialOrigin) {
        std::fprintf(stderr, "[rebase-probe] failed to cross alignTerrainChart boundary.\n");
        return false;
    }

    const auto evaluateBakedElevationAtWorldDirection = [&](const SurfaceExplorer& explorer, glm::dvec3 worldDirection,
                                                            float chunkEdgeMeters) -> float {
        const glm::dvec3 localDirection{glm::dot(worldDirection, explorer.east), glm::dot(worldDirection, explorer.up),
                                        glm::dot(worldDirection, explorer.south)};
        const glm::dvec2 chartMeters = radiusMeters * glm::dvec2{localDirection.x, localDirection.z} / localDirection.y;
        const double spacingMeters =
            static_cast<double>(chunkEdgeMeters) / static_cast<double>(cellsPerSurfaceChunkSide);
        const float originWest =
            static_cast<float>(std::floor(chartMeters.x / static_cast<double>(chunkEdgeMeters)) * chunkEdgeMeters);
        const float originNorth =
            static_cast<float>(std::floor(chartMeters.y / static_cast<double>(chunkEdgeMeters)) * chunkEdgeMeters);
        const glm::vec4 chunk{originWest, originNorth, chunkEdgeMeters, 0.0f};
        CachedSurfaceChunkGeometry baked{};
        bakeContinuousHeightfieldChunk(baked, chunk, invalidDelaunayTriangleHint, fixture.relief, planetary, explorer,
                                       radiusMeters, false);
        const glm::dvec2 gridCoordinate = (chartMeters - glm::dvec2{originWest, originNorth}) / spacingMeters;
        const int column0 = std::clamp(static_cast<int>(std::floor(gridCoordinate.x)), 0,
                                       static_cast<int>(cellsPerSurfaceChunkSide) - 1);
        const int row0 = std::clamp(static_cast<int>(std::floor(gridCoordinate.y)), 0,
                                    static_cast<int>(cellsPerSurfaceChunkSide) - 1);
        const float fractionX =
            static_cast<float>(std::clamp(gridCoordinate.x - static_cast<double>(column0), 0.0, 1.0));
        const float fractionY = static_cast<float>(std::clamp(gridCoordinate.y - static_cast<double>(row0), 0.0, 1.0));
        const auto cornerHeight = [&](int column, int row) noexcept {
            return evaluateBakedHeightfieldElevationMeters(baked.heightfieldRoofWords, {column, row});
        };
        const float northBlend =
            cornerHeight(column0, row0) + fractionX * (cornerHeight(column0 + 1, row0) - cornerHeight(column0, row0));
        const float southBlend = cornerHeight(column0, row0 + 1) +
                                 fractionX * (cornerHeight(column0 + 1, row0 + 1) - cornerHeight(column0, row0 + 1));
        return northBlend + fractionY * (southBlend - northBlend);
    };

    const auto projectScreenRow = [&](const SurfaceExplorer& explorer, glm::dvec3 worldDirection,
                                      double surfaceElevationMeters) -> double {
        const auto view = readSurfaceExplorerView(explorer, radiusMeters, &fixture.relief);
        const glm::dvec3 viewUp = glm::cross(view.right, view.look);
        constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
        const auto projection =
            engine::camera::computeReversedZProjectionMatrix(verticalFieldOfView, 1920.0f / 1080.0f, 0.06f, 4.0e6f);
        const glm::mat4 viewProjection =
            projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));
        const glm::dvec3 localDirection{glm::dot(worldDirection, explorer.east), glm::dot(worldDirection, explorer.up),
                                        glm::dot(worldDirection, explorer.south)};
        const glm::dvec2 chartMeters = radiusMeters * glm::dvec2{localDirection.x, localDirection.z} / localDirection.y;
        const glm::dvec3 point = projectSurfaceChart(chartMeters, radiusMeters) +
                                 surfaceChartUp(chartMeters, radiusMeters) * surfaceElevationMeters;
        const glm::vec4 clip = viewProjection * glm::vec4(glm::vec3(point - view.eyeMeters), 1.0f);
        const double normalizedY = static_cast<double>(clip.y / clip.w);
        return (0.5 - 0.5 * normalizedY) * 1080.0;
    };

    const glm::dvec3 nearTargetDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{3'042.0, 0.0}, radiusMeters);
    const glm::dvec3 midBlendDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{4'750.0, 0.0}, radiusMeters);
    const glm::dvec3 farBlendDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{61'000.0, 0.0}, radiusMeters);

    const float nearBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, nearTargetDirection, 64.0f);
    const float nearAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, nearTargetDirection, 64.0f);
    const double nearRowBefore = projectScreenRow(explorerBefore, nearTargetDirection, nearBeforeMeters);
    const double nearRowAfter = projectScreenRow(explorerAfter, nearTargetDirection, nearAfterMeters);
    const double nearScreenDeltaPixels = std::abs(nearRowAfter - nearRowBefore);

    const float midBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, midBlendDirection, 128.0f);
    const float midAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, midBlendDirection, 128.0f);
    const float farBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, farBlendDirection, 2'048.0f);
    const float farAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, farBlendDirection, 2'048.0f);

    // Ghost-border symmetric normal continuity across equal-size 256 m chunks.
    SurfaceExplorer normalExplorer = baseExplorer;
    normalExplorer.flying = false;
    std::vector<glm::vec4> normalChunks;
    normalChunks.reserve(64U);
    constexpr int normalEdgeMeters = 256;
    for (int row = -2; row < 6; ++row) {
        for (int column = 12; column < 20; ++column) {
            normalChunks.emplace_back(static_cast<float>(column * normalEdgeMeters),
                                      static_cast<float>(row * normalEdgeMeters), static_cast<float>(normalEdgeMeters),
                                      0.0f);
        }
    }
    SurfaceChunkGeometryCache normalCache;
    std::vector<const CachedSurfaceChunkGeometry*> normalEntries;
    std::size_t normalRemeshed = 0U;
    normalCache.beginFrame();
    normalCache.resolveStaticChunks(normalChunks, normalExplorer, radiusMeters, &fixture.relief, nullptr, normalEntries,
                                    normalRemeshed);
    const auto normalMetrics = measureEqualSizeChunkBorderContinuity(normalEntries, static_cast<float>(radiusMeters));

    const bool rebasePassed = nearScreenDeltaPixels <= 1.0 && std::abs(nearAfterMeters - nearBeforeMeters) <= 2.0f &&
                              std::abs(midAfterMeters - midBeforeMeters) <= 2.0f &&
                              std::abs(farAfterMeters - farBeforeMeters) <= 5.0f;
    const bool normalsPassed = normalMetrics.sharedEdgeCount == 112U &&
                               normalMetrics.maximumTerrainSlopeDegrees > 0.5 &&
                               normalMetrics.maximumElevationDifferenceMeters <= 0.001 &&
                               normalMetrics.maximumNormalAngleDifferenceDegrees <= 0.01;
    std::printf("  [rebase-probe] 3kmDelta=%.4f m (%.4f px) | 4.75kmDelta=%.4f m | 61kmDelta=%.4f m\n",
                std::abs(nearAfterMeters - nearBeforeMeters), nearScreenDeltaPixels,
                std::abs(midAfterMeters - midBeforeMeters), std::abs(farAfterMeters - farBeforeMeters));
    std::printf("  [normals-probe] edges=%zu | maxSlope=%.2f deg | maxElevDiff=%.6f m | maxNormalAngleDiff=%.6f deg\n",
                normalMetrics.sharedEdgeCount, normalMetrics.maximumTerrainSlopeDegrees,
                normalMetrics.maximumElevationDifferenceMeters, normalMetrics.maximumNormalAngleDifferenceDegrees);
    if (!rebasePassed || !normalsPassed) {
        std::fprintf(stderr, "[rebase/normals] FAILED (rebase=%d normals=%d).\n", rebasePassed ? 1 : 0,
                     normalsPassed ? 1 : 0);
        return false;
    }
    return true;
}

// Verifies crisp 0.25 m sub-voxel wet/dry shoreline temperature & albedo separation in evaluateDynamicFlowCell:
// dry rock 0.5 m inland past a 2.0 m shoreline stays cold (< 360 K) for both shallow (0.8 m) and deep (16.0 m)
// liquid pools, while wet pool points stay incandescent (> 1,450 K) and uniform cells stay bit-exact bilinear.
[[nodiscard]] bool verifyDynamicFlowCellCrispShoreline() {
    const auto makeFlowGrid = [](std::array<float, 4U> depthsMeters, std::array<float, 4U> temperaturesKelvin,
                                 std::array<glm::vec3, 4U> albedosRgb) {
        LocalSurfaceFlowSnapshot snapshot{};
        snapshot.gridSideCells = 2U;
        snapshot.cellSpacingMeters = 2.0;
        snapshot.halfExtentMeters = 2.0;
        snapshot.hasActiveMobileFlow = true;
        snapshot.surfaceElevationMeters = {100.0, 100.0, 100.0, 100.0};
        snapshot.mobileDepthMeters.assign(depthsMeters.begin(), depthsMeters.end());
        snapshot.temperatureKelvin.assign(temperaturesKelvin.begin(), temperaturesKelvin.end());
        snapshot.matteAlbedoRgb.assign(albedosRgb.begin(), albedosRgb.end());
        return snapshot;
    };

    const glm::vec3 wetAlbedo{0.05f, 0.048f, 0.045f};
    const glm::vec3 dryAlbedo{0.42f, 0.40f, 0.38f};
    const SampledSurfaceCell dummyBase{};

    const auto probeCell = [&](const LocalSurfaceFlowSnapshot& snapshot, float weightEast, float weightSouth) {
        DynamicFlowCellTemplate cellTemplate{
            .southWestIndex = 0U,
            .weightEast = weightEast,
            .weightSouth = weightSouth,
            .blendWeight = 1.0f,
            .baseElevationMeters = 100.0,
            .baseTemperatureKelvin = 320.0f,
            .baseMatteAlbedoRgb = dryAlbedo,
        };
        PackedAlbedoCache albedoCache{};
        return evaluateDynamicFlowCell(snapshot, cellTemplate, dummyBase, albedoCache);
    };

    const auto shallowShore = makeFlowGrid({0.8f, 0.0f, 0.8f, 0.0f}, {1'500.0f, 320.0f, 1'500.0f, 320.0f},
                                           {wetAlbedo, dryAlbedo, wetAlbedo, dryAlbedo});
    const auto shallowWetInterior = probeCell(shallowShore, 0.25f, 0.5f);
    const auto shallowDryInlandHalfMeter = probeCell(shallowShore, 0.75f, 0.5f);
    const auto shallowWetEdge = probeCell(shallowShore, 0.0f, 0.5f);
    const auto shallowDryEdge = probeCell(shallowShore, 1.0f, 0.5f);

    const auto deepShore = makeFlowGrid({16.0f, 0.0f, 16.0f, 0.0f}, {1'500.0f, 320.0f, 1'500.0f, 320.0f},
                                        {wetAlbedo, dryAlbedo, wetAlbedo, dryAlbedo});
    const auto deepWetInterior = probeCell(deepShore, 0.25f, 0.5f);
    const auto deepDryInlandHalfMeter = probeCell(deepShore, 0.75f, 0.5f);

    const auto uniformWet = makeFlowGrid({0.8f, 1.2f, 0.9f, 1.5f}, {1'480.0f, 1'520.0f, 1'490.0f, 1'510.0f},
                                         {wetAlbedo, wetAlbedo, wetAlbedo, wetAlbedo});
    const auto uniformWetSample = probeCell(uniformWet, 0.35f, 0.60f);
    const float expectedUniformWetKelvin =
        static_cast<float>((1.0 - 0.35) * (1.0 - 0.60) * 1'480.0 + 0.35 * (1.0 - 0.60) * 1'520.0 +
                           (1.0 - 0.35) * 0.60 * 1'490.0 + 0.35 * 0.60 * 1'510.0);

    const auto uniformDry = makeFlowGrid({0.0f, 0.0f, 0.0f, 0.0f}, {310.0f, 330.0f, 320.0f, 340.0f},
                                         {dryAlbedo, dryAlbedo, dryAlbedo, dryAlbedo});
    const auto uniformDrySample = probeCell(uniformDry, 0.35f, 0.60f);
    const float expectedUniformDryKelvin =
        static_cast<float>((1.0 - 0.35) * (1.0 - 0.60) * 310.0 + 0.35 * (1.0 - 0.60) * 330.0 +
                           (1.0 - 0.35) * 0.60 * 320.0 + 0.35 * 0.60 * 340.0);

    const bool uniformBitExact = std::bit_cast<std::uint32_t>(uniformWetSample.surfaceTemperatureKelvin) ==
                                     std::bit_cast<std::uint32_t>(expectedUniformWetKelvin) &&
                                 std::bit_cast<std::uint32_t>(uniformDrySample.surfaceTemperatureKelvin) ==
                                     std::bit_cast<std::uint32_t>(expectedUniformDryKelvin);
    const bool passed =
        shallowWetInterior.surfaceTemperatureKelvin > 1'450.0f &&
        shallowDryInlandHalfMeter.surfaceTemperatureKelvin < 360.0f &&
        shallowDryInlandHalfMeter.matteAlbedoRgb.r > 0.38f && shallowWetEdge.surfaceTemperatureKelvin == 1'500.0f &&
        shallowDryEdge.surfaceTemperatureKelvin == 320.0f && deepWetInterior.surfaceTemperatureKelvin > 1'450.0f &&
        deepDryInlandHalfMeter.surfaceTemperatureKelvin < 360.0f && uniformBitExact;

    std::printf("  [4G-4f] dynamic-flow-shoreline shallow(wet=%.1f K dry0.5m=%.1f K dryAlbedoR=%.2f) "
                "deep16m(wet=%.1f K dry0.5m=%.1f K) uniformBitExact=%d\n",
                shallowWetInterior.surfaceTemperatureKelvin, shallowDryInlandHalfMeter.surfaceTemperatureKelvin,
                shallowDryInlandHalfMeter.matteAlbedoRgb.r, deepWetInterior.surfaceTemperatureKelvin,
                deepDryInlandHalfMeter.surfaceTemperatureKelvin, uniformBitExact ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[4G-4f] FAILED dynamic flow crisp shoreline verification.\n");
    }
    return passed;
}

// Verifies that deep-ocean dynamic water cells inside the 16 m SWE active-layer cap preserve the full planetary ocean
// column depth (e.g., 2,353.59 m -> opticalDepthHint = 256 m), while shallow and drained cells keep exact shallow
// depth.
[[nodiscard]] bool verifyDynamicWaterFullColumnDepthPreservation() {
    const auto makeWaterSnapshot = [](float mobileDepthMeters, double surfaceElevationMeters, bool initiallyWetOcean) {
        LocalSurfaceFlowSnapshot snapshot{};
        snapshot.fluidKind = SurfaceFlowFluidKind::Water;
        snapshot.gridSideCells = 2U;
        snapshot.cellSpacingMeters = 2.0;
        snapshot.halfExtentMeters = 2.0;
        snapshot.hasActiveMobileFlow = true;
        snapshot.surfaceElevationMeters.assign(4U, surfaceElevationMeters);
        snapshot.mobileDepthMeters.assign(4U, mobileDepthMeters);
        snapshot.temperatureKelvin.assign(4U, 576.0f);
        snapshot.matteAlbedoRgb.assign(4U, glm::vec3{0.02f, 0.03f, 0.05f});
        snapshot.initialWaterMask.assign(4U, initiallyWetOcean ? 1U : 0U);
        return snapshot;
    };

    const auto probeWaterColumn = [](const LocalSurfaceFlowSnapshot& snapshot, double solidBedElevationMeters,
                                     double planetaryWaterDepthMeters, bool planetaryHasWater) {
        DynamicFlowCellTemplate cellTemplate{};
        cellTemplate.southWestIndex = 0U;
        cellTemplate.weightEast = 0.5f;
        cellTemplate.weightSouth = 0.5f;
        cellTemplate.blendWeight = 1.0f;
        cellTemplate.baseElevationMeters = planetaryHasWater ? 0.0 : solidBedElevationMeters;
        cellTemplate.baseTemperatureKelvin = 576.0f;
        cellTemplate.baseMatteAlbedoRgb = {0.20f, 0.17f, 0.14f};
        cellTemplate.oceanSurfaceDecomposition.hasWater = planetaryHasWater;
        cellTemplate.oceanSurfaceDecomposition.hasNearbyWaterSurface = planetaryHasWater;
        cellTemplate.oceanSurfaceDecomposition.solidBedElevationMeters = solidBedElevationMeters;
        cellTemplate.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters = 0.0;
        cellTemplate.oceanSurfaceDecomposition.effectiveWaterDepthMeters = planetaryWaterDepthMeters;
        cellTemplate.oceanSurfaceDecomposition.dryBedAlbedoRgb = {0.20f, 0.17f, 0.14f};
        cellTemplate.oceanSurfaceDecomposition.seabedWetnessFraction = planetaryHasWater ? 1.0f : 0.0f;
        SampledSurfaceCell baseCell{};
        baseCell.column = makeSurfaceVoxelColumn(cellTemplate.baseElevationMeters);
        baseCell.surfaceTemperatureKelvin = 576.0f;
        baseCell.matteAlbedoRgb = cellTemplate.baseMatteAlbedoRgb;
        PackedAlbedoCache albedoCache{};
        TranslucentWaterSample waterSample{};
        static_cast<void>(
            evaluateDynamicFlowCell(snapshot, cellTemplate, baseCell, albedoCache, nullptr, &waterSample, true));
        return waterSample;
    };

    const TranslucentWaterSample deepAbyssalSample =
        probeWaterColumn(makeWaterSnapshot(16.0f, 0.0, true), -2'353.59, 2'353.59, true);
    const TranslucentWaterSample shallowShelfSample =
        probeWaterColumn(makeWaterSnapshot(5.0f, 0.0, true), -5.0, 5.0, true);
    const TranslucentWaterSample drainedCellSample =
        probeWaterColumn(makeWaterSnapshot(0.0f, -5.0, true), -5.0, 5.0, true);
    const TranslucentWaterSample dryOverlandFloodSample =
        probeWaterColumn(makeWaterSnapshot(1.25f, 11.25, false), 10.0, 0.0, false);

    const float deepOpticalDepthHint = std::clamp(static_cast<float>(deepAbyssalSample.waterDepthMeters), 0.0f, 256.0f);
    const auto probeUncachedFlowOverlayFallback = [](double solidBedElevationMeters, double planetaryWaterDepthMeters,
                                                     double dynamicWaterDepthMeters,
                                                     double pureLiquidWaterElevationMeters) {
        SurfaceMaterialSample materialSample{};
        materialSample.column = makeSurfaceVoxelColumn(pureLiquidWaterElevationMeters);
        materialSample.surfaceTemperatureKelvin = 576.0f;
        materialSample.matteAlbedoRgb = {0.20f, 0.17f, 0.14f};
        materialSample.oceanSurfaceDecomposition.hasWater = planetaryWaterDepthMeters > 0.0;
        materialSample.oceanSurfaceDecomposition.hasNearbyWaterSurface = planetaryWaterDepthMeters > 0.0;
        materialSample.oceanSurfaceDecomposition.solidBedElevationMeters = solidBedElevationMeters;
        materialSample.oceanSurfaceDecomposition.waterSurfaceReferenceElevationMeters = 0.0;
        materialSample.oceanSurfaceDecomposition.planetaryWaterDepthMeters = planetaryWaterDepthMeters;
        materialSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters = planetaryWaterDepthMeters;
        materialSample.oceanSurfaceDecomposition.dryBedAlbedoRgb = {0.20f, 0.17f, 0.14f};
        materialSample.oceanSurfaceDecomposition.seabedWetnessFraction = 1.0f;
        updateSurfaceSampleOceanStateFromFlowOverlay(SurfaceFlowFluidKind::Water, dynamicWaterDepthMeters, 0.0f, 0.0f,
                                                     materialSample, pureLiquidWaterElevationMeters, 0.0, 0.0, true);
        TranslucentWaterSample fallbackWaterSample{};
        static_cast<void>(resolveOpaquePassCellFromMaterialSample(materialSample, pureLiquidWaterElevationMeters,
                                                                  &fallbackWaterSample, nullptr));
        return fallbackWaterSample;
    };
    const TranslucentWaterSample uncachedDeepFallback =
        probeUncachedFlowOverlayFallback(-2'353.59, 2'353.59, 16.0, 0.0);
    const TranslucentWaterSample uncachedShallowFallback = probeUncachedFlowOverlayFallback(-5.0, 5.0, 5.0, 0.0);
    const TranslucentWaterSample uncachedTroughFallback = probeUncachedFlowOverlayFallback(-5.0, 5.0, 0.5, -4.5);
    const TranslucentWaterSample uncachedDrainedFallback = probeUncachedFlowOverlayFallback(-5.0, 5.0, 0.0, -5.0);

    const bool uncachedFallbackPassed =
        uncachedDeepFallback.hasWater && uncachedDeepFallback.waterDepthMeters > 2'350.0 &&
        uncachedShallowFallback.hasWater && std::abs(uncachedShallowFallback.waterDepthMeters - 5.0) < 1.0e-3 &&
        uncachedTroughFallback.hasWater && std::abs(uncachedTroughFallback.waterDepthMeters - 0.5) < 1.0e-3 &&
        !uncachedDrainedFallback.hasWater && uncachedDrainedFallback.waterDepthMeters == 0.0;
    const bool passed = deepAbyssalSample.hasWater && deepAbyssalSample.waterDepthMeters > 2'350.0 &&
                        deepOpticalDepthHint == 256.0f && shallowShelfSample.hasWater &&
                        std::abs(shallowShelfSample.waterDepthMeters - 5.0) < 1.0e-3 && !drainedCellSample.hasWater &&
                        drainedCellSample.waterDepthMeters == 0.0 && dryOverlandFloodSample.hasWater &&
                        std::abs(dryOverlandFloodSample.waterDepthMeters - 1.25) < 1.0e-3 && uncachedFallbackPassed;
    std::printf("  [dynamic-water-depth] deep2354m=%.2f m (hint=%.1f m) shallow5m=%.2f m drained=%.2f m "
                "overland1.25m=%.2f m | uncached(deep=%.2f m shallow=%.2f m trough=%.2f m drained=%.2f m) pass=%d\n",
                deepAbyssalSample.waterDepthMeters, deepOpticalDepthHint, shallowShelfSample.waterDepthMeters,
                drainedCellSample.waterDepthMeters, dryOverlandFloodSample.waterDepthMeters,
                uncachedDeepFallback.waterDepthMeters, uncachedShallowFallback.waterDepthMeters,
                uncachedTroughFallback.waterDepthMeters, uncachedDrainedFallback.waterDepthMeters, passed ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[dynamic-water-depth] FAILED full water column depth preservation check.\n");
    }
    return passed;
}

[[nodiscard]] bool cachedChunkGeometryMatchesBitExact(const CachedSurfaceChunkGeometry& first,
                                                      const CachedSurfaceChunkGeometry& second) noexcept {
    const auto geometryWordBuffersMatchBitExact = [](const std::vector<glm::vec4>& left,
                                                     const std::vector<glm::vec4>& right) noexcept {
        if (left.size() != right.size()) {
            return false;
        }
        return left.empty() || std::memcmp(left.data(), right.data(), left.size() * sizeof(glm::vec4)) == 0;
    };
    return first.roofKind == second.roofKind &&
           std::memcmp(first.uniformRoofWords.data(), second.uniformRoofWords.data(),
                       first.uniformRoofWords.size() * sizeof(glm::vec4)) == 0 &&
           geometryWordBuffersMatchBitExact(first.heightfieldRoofWords, second.heightfieldRoofWords) &&
           geometryWordBuffersMatchBitExact(first.gapWords, second.gapWords) &&
           geometryWordBuffersMatchBitExact(first.waterSurfaceWords, second.waterSurfaceWords);
}

[[nodiscard]] engine::surfaceBolides::UpcomingBolideForecast makeTestBolideCraterForecast(
    glm::dvec3 siteDirection, std::uint64_t eventIdentifier, float rimRadiusMeters, float excavationDepthMeters,
    float rimHeightMeters, double impactAngleRadians, double projectileDiameterMeters,
    double projectileMassKilograms) noexcept {
    engine::surfaceBolides::UpcomingBolideForecast forecast{};
    forecast.eventIdentifier = eventIdentifier;
    forecast.impactTimestamp = engine::surfaceBolides::ExactBolideTimestamp{10'000, 0.0};
    forecast.impactTimeSeconds = 10'000.0;
    forecast.impactDirectionUnit = {siteDirection.x, siteDirection.y, siteDirection.z};
    forecast.projectileDiameterMeters = projectileDiameterMeters;
    forecast.projectileDensityKilogramsPerCubicMeter = 7870.0;
    forecast.projectileMassKilograms = projectileMassKilograms;
    forecast.isMetallicIron = true;
    forecast.impactSpeedMetersPerSecond = 18'000.0;
    forecast.impactAngleRadians = impactAngleRadians;
    forecast.predictedCrater.centerDirectionX = static_cast<float>(forecast.impactDirectionUnit.coordinateX);
    forecast.predictedCrater.centerDirectionY = static_cast<float>(forecast.impactDirectionUnit.coordinateY);
    forecast.predictedCrater.centerDirectionZ = static_cast<float>(forecast.impactDirectionUnit.coordinateZ);
    forecast.predictedCrater.rimRadiusMeters = rimRadiusMeters;
    forecast.predictedCrater.excavationDepthMeters = excavationDepthMeters;
    forecast.predictedCrater.rimHeightMeters = rimHeightMeters;
    forecast.predictedCrater.impactAngleRadians = static_cast<float>(impactAngleRadians);
    forecast.predictedPeakShockFloorTemperatureKelvin = 1'950.0;
    return forecast;
}

[[nodiscard]] bool verifyLiveBolideSelectiveChunkInvalidation(HighReliefColumnFixture& fixture) {
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, fixture.radiusMeters);

    const std::array<glm::vec4, 2U> chunks{
        glm::vec4{-8.0f, -8.0f, 16.0f, 0.0f},
        glm::vec4{400.0f, 400.0f, 16.0f, 0.0f},
    };
    auto relief = std::make_shared<const SurfaceRelief>(fixture.relief);
    SurfaceChunkGeometryCache cache;
    std::vector<const CachedSurfaceChunkGeometry*> resolved;
    std::size_t remeshedCount = 0U;

    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    if (remeshedCount != 2U || resolved.size() != 2U) {
        return false;
    }

    const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const auto forecast = makeTestBolideCraterForecast(fixture.siteDirection, 9001U, 14.0f, 4.2f, 1.1f,
                                                       0.25 * std::numbers::pi, 2.0, 32'966.0);

    auto ledger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    ledger->ledgerRevision = 1U;
    ledger->thermalBucketRevision = 1U;
    ledger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 2.0);
    if (!ledger->craters.append(
            engine::surfaceBolides::buildPersistentBolideCraterEdit(forecast, fixture.radiusMeters, 290.0, catalog)) ||
        ledger->craters.empty()) {
        std::fprintf(stderr, "[overlay-cache] Failed to append bolide crater fixture.\n");
        return false;
    }

    relief = attachLiveBolideCraterLedger(relief, ledger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t impactRemeshed = remeshedCount;
    const bool hotFlagOnCraterChunk = resolved.size() == 2U && resolved[0U]->bakedWithIncandescentLiveBolide &&
                                      !resolved[1U]->bakedWithIncandescentLiveBolide;

    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t steadyRemeshed = remeshedCount;

    auto warmCooledLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*ledger);
    warmCooledLedger->thermalBucketRevision = 2U;
    warmCooledLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 60.0);
    relief = attachLiveBolideCraterLedger(relief, warmCooledLedger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t coolingRemeshed = remeshedCount;
    if (resolved.size() != 2U) {
        std::fprintf(stderr, "[overlay-cache] Expected 2 resolved static bolide chunks, got %zu.\n", resolved.size());
        return false;
    }
    const CachedSurfaceChunkGeometry hotStaticChunkSnapshot = *resolved[0U];

    // Jump straight across the 540 K invalidation hysteresis threshold (580 K visible threshold - 40 K hysteresis)
    // with ledgerRevision unchanged: the previously incandescent chunk must invalidate once, match a freshly built
    // cold cache bit-for-bit, clear its incandescent flag, and skip subsequent cold thermalBucketRevision bumps.
    auto extinguishedLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*ledger);
    extinguishedLedger->thermalBucketRevision = 3U;
    extinguishedLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 10'000.0);
    const double hotFloorKelvin = engine::surfaceBolides::evaluateBolideCraterFloorTemperatureKelvin(
        *ledger->craters.begin(), warmCooledLedger->currentTimestamp);
    const double coldFloorKelvin = engine::surfaceBolides::evaluateBolideCraterFloorTemperatureKelvin(
        *extinguishedLedger->craters.begin(), extinguishedLedger->currentTimestamp);
    const double bolideMinimumInvalidationKelvin =
        engine::surfaceBolides::craterFloorVisibleIncandescenceThresholdKelvin -
        engine::surfaceBolides::craterFloorThermalInvalidationHysteresisKelvin;

    relief = attachLiveBolideCraterLedger(relief, extinguishedLedger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t extinctionRemeshed = remeshedCount;
    const bool coldFlagCleared = resolved.size() == 2U && !resolved[0U]->bakedWithIncandescentLiveBolide &&
                                 !resolved[1U]->bakedWithIncandescentLiveBolide;

    SurfaceChunkGeometryCache freshColdCache;
    std::vector<const CachedSurfaceChunkGeometry*> freshColdResolved;
    std::size_t freshColdRemeshed = 0U;
    freshColdCache.beginFrame();
    freshColdCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, freshColdResolved,
                                       freshColdRemeshed);
    const bool hotDiffersFromCold = freshColdResolved.size() == 2U &&
                                    !cachedChunkGeometryMatchesBitExact(hotStaticChunkSnapshot, *freshColdResolved[0U]);
    const bool extinctionMatchesFreshColdBitExact =
        resolved.size() == 2U && freshColdResolved.size() == 2U &&
        cachedChunkGeometryMatchesBitExact(*resolved[0U], *freshColdResolved[0U]);

    auto postExtinctionLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*extinguishedLedger);
    postExtinctionLedger->thermalBucketRevision = 4U;
    postExtinctionLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 10'100.0);
    relief = attachLiveBolideCraterLedger(relief, postExtinctionLedger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t postExtinctionRemeshed = remeshedCount;

    // Also verify CachedDynamicChunkBase invalidates once on live bolide thermal extinction using a 4 m fine
    // continuous heightfield chunk straddling the flow boundary.
    auto flowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    const glm::dvec3 flowCenterDirection =
        computeSurfaceChartDirection(explorer, glm::dvec2{4.0, 0.0}, fixture.radiusMeters);
    const SurfaceExplorer flowFrame = placeSurfaceExplorer(flowCenterDirection);
    flowSnapshot->centerDirectionUnit = flowFrame.up;
    flowSnapshot->eastAxisUnit = flowFrame.east;
    flowSnapshot->southAxisUnit = flowFrame.south;
    flowSnapshot->planetRadiusMeters = fixture.radiusMeters;
    flowSnapshot->gridSideCells = 4U;
    flowSnapshot->cellSpacingMeters = 2.0;
    flowSnapshot->halfExtentMeters = 4.0;
    flowSnapshot->hasActiveMobileFlow = true;
    flowSnapshot->ambientSkinTemperatureKelvin = 290.0;
    flowSnapshot->patchRevision = 1U;
    const std::size_t flowCellCount =
        static_cast<std::size_t>(flowSnapshot->gridSideCells) * flowSnapshot->gridSideCells;
    flowSnapshot->surfaceElevationMeters.assign(flowCellCount, 100.0);
    flowSnapshot->mobileDepthMeters.assign(flowCellCount, 0.5f);
    flowSnapshot->temperatureKelvin.assign(flowCellCount, 320.0f);
    flowSnapshot->matteAlbedoRgb.assign(flowCellCount, glm::vec3{0.18f, 0.18f, 0.20f});

    auto dynamicHotRelief = attachLocalSurfaceFlowSnapshot(
        attachLiveBolideCraterLedger(std::make_shared<const SurfaceRelief>(fixture.relief), warmCooledLedger),
        flowSnapshot);
    auto dynamicColdRelief = attachLocalSurfaceFlowSnapshot(
        attachLiveBolideCraterLedger(std::make_shared<const SurfaceRelief>(fixture.relief), extinguishedLedger),
        flowSnapshot);
    auto dynamicPostColdRelief = attachLocalSurfaceFlowSnapshot(
        attachLiveBolideCraterLedger(std::make_shared<const SurfaceRelief>(fixture.relief), postExtinctionLedger),
        flowSnapshot);

    const std::array<glm::vec4, 1U> dynamicChunks{glm::vec4{-2.0f, -2.0f, 4.0f, 0.0f}};
    SurfaceChunkGeometryCache dynamicCache;
    std::vector<glm::vec4> staticFallbackChunks;
    std::vector<const CachedSurfaceChunkGeometry*> dynamicResolved;
    std::size_t dynamicRemeshed = 0U;
    bool dynamicChanged = false;
    dynamicCache.beginFrame();
    dynamicCache.resolveDynamicChunks(dynamicChunks, explorer, fixture.radiusMeters, *dynamicHotRelief, *flowSnapshot,
                                      nullptr, staticFallbackChunks, dynamicResolved, dynamicRemeshed, dynamicChanged);
    const bool dynamicHotBaked = dynamicRemeshed == 1U && dynamicChanged && dynamicResolved.size() == 1U &&
                                 dynamicResolved[0U]->roofKind == SurfaceChunkRoofKind::Heightfield &&
                                 !dynamicResolved[0U]->heightfieldRoofWords.empty();
    const CachedSurfaceChunkGeometry hotDynamicSnapshot =
        dynamicResolved.empty() ? CachedSurfaceChunkGeometry{} : *dynamicResolved[0U];

    dynamicCache.beginFrame();
    dynamicCache.resolveDynamicChunks(dynamicChunks, explorer, fixture.radiusMeters, *dynamicColdRelief, *flowSnapshot,
                                      nullptr, staticFallbackChunks, dynamicResolved, dynamicRemeshed, dynamicChanged);
    const bool dynamicExtinctionRemeshed = dynamicRemeshed == 1U && dynamicChanged && dynamicResolved.size() == 1U &&
                                           dynamicResolved[0U]->roofKind == SurfaceChunkRoofKind::Heightfield &&
                                           !dynamicResolved[0U]->heightfieldRoofWords.empty();

    SurfaceChunkGeometryCache freshColdDynamicCache;
    std::vector<glm::vec4> freshStaticFallback;
    std::vector<const CachedSurfaceChunkGeometry*> freshColdDynamicResolved;
    std::size_t freshDynamicRemeshed = 0U;
    bool freshDynamicChanged = false;
    freshColdDynamicCache.beginFrame();
    freshColdDynamicCache.resolveDynamicChunks(dynamicChunks, explorer, fixture.radiusMeters, *dynamicColdRelief,
                                               *flowSnapshot, nullptr, freshStaticFallback, freshColdDynamicResolved,
                                               freshDynamicRemeshed, freshDynamicChanged);
    const bool dynamicHotDiffersFromCold =
        freshColdDynamicResolved.size() == 1U &&
        !cachedChunkGeometryMatchesBitExact(hotDynamicSnapshot, *freshColdDynamicResolved[0U]);
    const bool dynamicExtinctionMatchesFreshCold =
        dynamicResolved.size() == 1U && freshColdDynamicResolved.size() == 1U &&
        cachedChunkGeometryMatchesBitExact(*dynamicResolved[0U], *freshColdDynamicResolved[0U]);

    dynamicCache.beginFrame();
    dynamicCache.resolveDynamicChunks(dynamicChunks, explorer, fixture.radiusMeters, *dynamicPostColdRelief,
                                      *flowSnapshot, nullptr, staticFallbackChunks, dynamicResolved, dynamicRemeshed,
                                      dynamicChanged);
    const bool dynamicPostExtinctionIdle = dynamicRemeshed == 0U && !dynamicChanged;

    // Also verify live seismic emergent-melt fissure thermal extinction invalidation across a large time jump.
    engine::seismicMechanics::PersistentSeismicFissureEdit fissure{};
    fissure.eventIdentifier = 7001U;
    fissure.ruptureTimestamp = engine::surfaceBolides::ExactBolideTimestamp{20'000, 0.0};
    fissure.centerDirectionUnit = explorer.up;
    fissure.strikeAxisUnit = explorer.east;
    fissure.crossAxisUnit = explorer.south;
    fissure.boundingCenterDirection = {explorer.up.x, explorer.up.y, explorer.up.z};
    fissure.planetRadiusMeters = fixture.radiusMeters;
    fissure.boundingRadiusMeters = 22.0;
    fissure.minimumNormalDot = std::cos(28.0 / fixture.radiusMeters);
    fissure.halfLengthMeters = 10.0;
    fissure.maximumHalfWidthMeters = 3.0;
    fissure.maximumDepthMeters = 3.25;
    fissure.hasEmergentMelt = true;
    fissure.meltTransferredToSurfaceFlow = false;
    fissure.emergentMeltInitialTemperatureKelvin = 1'500.0;
    fissure.ambientFloorTemperatureKelvin = 290.0;
    fissure.radiativeCoolingRateCoefficient = 5.0e-12;
    fissure.emergentMeltFillDepthMeters = 1.0;

    auto seismicHotLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>();
    seismicHotLedger->ledgerRevision = 1U;
    seismicHotLedger->thermalBucketRevision = 1U;
    seismicHotLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(fissure.ruptureTimestamp, 2.0);
    if (!seismicHotLedger->fissures.append(fissure) || seismicHotLedger->fissures.empty()) {
        std::fprintf(stderr, "[overlay-cache] Failed to append seismic fissure fixture.\n");
        return false;
    }

    auto seismicRelief = std::make_shared<const SurfaceRelief>(fixture.relief);
    SurfaceChunkGeometryCache seismicCache;
    seismicCache.beginFrame();
    seismicCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, seismicRelief.get(), nullptr, resolved,
                                     remeshedCount);
    const bool seismicInitialBaked = remeshedCount == 2U;

    seismicRelief = attachLiveSeismicLedger(seismicRelief, seismicHotLedger);
    seismicCache.beginFrame();
    seismicCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, seismicRelief.get(), nullptr, resolved,
                                     remeshedCount);
    const std::size_t seismicRuptureRemeshed = remeshedCount;
    if (resolved.size() != 2U) {
        std::fprintf(stderr, "[overlay-cache] Expected 2 resolved static seismic chunks, got %zu.\n", resolved.size());
        return false;
    }
    const bool seismicHotFlagged =
        resolved[0U]->bakedWithIncandescentLiveSeismic && !resolved[1U]->bakedWithIncandescentLiveSeismic;
    const CachedSurfaceChunkGeometry hotSeismicChunkSnapshot = *resolved[0U];

    auto seismicColdLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>(*seismicHotLedger);
    seismicColdLedger->thermalBucketRevision = 2U;
    seismicColdLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(fissure.ruptureTimestamp, 20'000.0);
    const double seismicHotKelvin = engine::seismicMechanics::evaluateFissureEmergentMeltTemperatureKelvin(
        fissure, seismicHotLedger->currentTimestamp);
    const double seismicColdKelvin = engine::seismicMechanics::evaluateFissureEmergentMeltTemperatureKelvin(
        fissure, seismicColdLedger->currentTimestamp);
    const double seismicMinimumInvalidationKelvin =
        engine::seismicMechanics::fissureVisibleIncandescenceThresholdKelvin -
        engine::seismicMechanics::fissureThermalInvalidationHysteresisKelvin;

    seismicRelief = attachLiveSeismicLedger(seismicRelief, seismicColdLedger);
    seismicCache.beginFrame();
    seismicCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, seismicRelief.get(), nullptr, resolved,
                                     remeshedCount);
    const std::size_t seismicExtinctionRemeshed = remeshedCount;
    const bool seismicColdFlagCleared = resolved.size() == 2U && !resolved[0U]->bakedWithIncandescentLiveSeismic &&
                                        !resolved[1U]->bakedWithIncandescentLiveSeismic;

    SurfaceChunkGeometryCache freshColdSeismicCache;
    std::vector<const CachedSurfaceChunkGeometry*> freshColdSeismicResolved;
    std::size_t freshColdSeismicRemeshed = 0U;
    freshColdSeismicCache.beginFrame();
    freshColdSeismicCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, seismicRelief.get(), nullptr,
                                              freshColdSeismicResolved, freshColdSeismicRemeshed);
    const bool seismicHotDiffersFromCold =
        freshColdSeismicResolved.size() == 2U &&
        !cachedChunkGeometryMatchesBitExact(hotSeismicChunkSnapshot, *freshColdSeismicResolved[0U]);
    const bool seismicExtinctionMatchesFreshCold =
        resolved.size() == 2U && freshColdSeismicResolved.size() == 2U &&
        cachedChunkGeometryMatchesBitExact(*resolved[0U], *freshColdSeismicResolved[0U]);

    auto seismicPostColdLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>(*seismicColdLedger);
    seismicPostColdLedger->thermalBucketRevision = 3U;
    seismicPostColdLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(fissure.ruptureTimestamp, 20'100.0);
    seismicRelief = attachLiveSeismicLedger(seismicRelief, seismicPostColdLedger);
    seismicCache.beginFrame();
    seismicCache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, seismicRelief.get(), nullptr, resolved,
                                     remeshedCount);
    const std::size_t seismicPostExtinctionRemeshed = remeshedCount;

    const bool bolidePassed =
        impactRemeshed == 1U && hotFlagOnCraterChunk && steadyRemeshed == 0U && coolingRemeshed == 1U &&
        hotFloorKelvin >= engine::surfaceBolides::craterFloorVisibleIncandescenceThresholdKelvin &&
        coldFloorKelvin < bolideMinimumInvalidationKelvin && extinctionRemeshed == 1U && coldFlagCleared &&
        hotDiffersFromCold && extinctionMatchesFreshColdBitExact && postExtinctionRemeshed == 0U;
    const bool dynamicPassed = dynamicHotBaked && dynamicExtinctionRemeshed && dynamicHotDiffersFromCold &&
                               dynamicExtinctionMatchesFreshCold && dynamicPostExtinctionIdle;
    const bool seismicPassed =
        seismicInitialBaked && seismicRuptureRemeshed == 1U && seismicHotFlagged &&
        seismicHotKelvin >= engine::seismicMechanics::fissureVisibleIncandescenceThresholdKelvin &&
        seismicColdKelvin < seismicMinimumInvalidationKelvin && seismicExtinctionRemeshed == 1U &&
        seismicColdFlagCleared && seismicHotDiffersFromCold && seismicExtinctionMatchesFreshCold &&
        seismicPostExtinctionRemeshed == 0U;
    const bool passed = bolidePassed && dynamicPassed && seismicPassed;
    std::printf("  [overlay-cache] bolide(impact=%zu/2 steady=%zu/2 cool=%zu/2 ext=%zu/2 post=%zu/2 T=%.1f->%.1fK "
                "bitExact=%d) | dynamic(ext=%d bitExact=%d postIdle=%d) | seismic(rupture=%zu/2 ext=%zu/2 post=%zu/2 "
                "T=%.1f->%.1fK bitExact=%d)\n",
                impactRemeshed, steadyRemeshed, coolingRemeshed, extinctionRemeshed, postExtinctionRemeshed,
                hotFloorKelvin, coldFloorKelvin, extinctionMatchesFreshColdBitExact ? 1 : 0,
                dynamicExtinctionRemeshed ? 1 : 0, dynamicExtinctionMatchesFreshCold ? 1 : 0,
                dynamicPostExtinctionIdle ? 1 : 0, seismicRuptureRemeshed, seismicExtinctionRemeshed,
                seismicPostExtinctionRemeshed, seismicHotKelvin, seismicColdKelvin,
                seismicExtinctionMatchesFreshCold ? 1 : 0);
    if (!passed) {
        std::fprintf(
            stderr, "[overlay-cache] Thermal extinction cache invalidation FAILED (bolide=%d dynamic=%d seismic=%d).\n",
            bolidePassed ? 1 : 0, dynamicPassed ? 1 : 0, seismicPassed ? 1 : 0);
    }
    return passed;
}

[[nodiscard]] float decodeHalfBitsToSinglePrecision(std::uint16_t halfBits) noexcept {
    const std::uint32_t sign = (static_cast<std::uint32_t>(halfBits) & 0x8000U) << 16U;
    const std::uint32_t exponent = (halfBits >> 10U) & 0x1FU;
    const std::uint32_t mantissa = halfBits & 0x03FFU;
    if (exponent == 0U) {
        if (mantissa == 0U) {
            return std::bit_cast<float>(sign);
        }
        const float signedScale = (sign != 0U) ? -1.0f : 1.0f;
        return signedScale * std::ldexp(static_cast<float>(mantissa), -24);
    }
    if (exponent == 31U) {
        return 0.0f;
    }
    const std::uint32_t singleBits = sign | ((exponent + 112U) << 23U) | (mantissa << 13U);
    return std::bit_cast<float>(singleBits);
}

// Verifies Pass 3 Round 1 fixes:
//  1) Disjoint clipmap dirty updates under simultaneous scroll + flow patchRevision bump (zero parallel race/overlap).
//  2) Live bolide craters reflected in clipmap elevation & emission with revision-gated invalidation.
//  3) SurfaceChunkCacheIdentity distinguishes distinct planets sharing identical baseRevision == 1.
[[nodiscard]] bool verifyClipmapDisjointScrollLiveBolidesAndCacheIdentity(HighReliefColumnFixture& fixture) {
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, fixture.radiusMeters);
    explorer.chartMeters = {128.0, 0.0};

    auto flowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    flowSnapshot->centerDirectionUnit = explorer.up;
    flowSnapshot->eastAxisUnit = explorer.east;
    flowSnapshot->southAxisUnit = explorer.south;
    flowSnapshot->planetRadiusMeters = fixture.radiusMeters;
    flowSnapshot->gridSideCells = 128U;
    flowSnapshot->cellSpacingMeters = 2.0;
    flowSnapshot->halfExtentMeters = 128.0;
    flowSnapshot->hasActiveMobileFlow = true;
    flowSnapshot->ambientSkinTemperatureKelvin = 320.0;
    flowSnapshot->patchRevision = 1U;
    const std::size_t flowCellCount =
        static_cast<std::size_t>(flowSnapshot->gridSideCells) * flowSnapshot->gridSideCells;
    flowSnapshot->surfaceElevationMeters.assign(flowCellCount, 120.0);
    flowSnapshot->mobileDepthMeters.assign(flowCellCount, 0.5f);
    flowSnapshot->temperatureKelvin.assign(flowCellCount, 1'480.0f);
    flowSnapshot->matteAlbedoRgb.assign(flowCellCount, glm::vec3{0.05f, 0.048f, 0.045f});

    SurfaceRelief flowRelief = fixture.relief;
    flowRelief.localFlow = flowSnapshot;

    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> rings{};
    SurfaceClipmapTrackingState tracking{};
    core::WorkQueue workQueue(4U);
    static_cast<void>(
        updateSurfaceClipmapRings(rings, tracking, explorer, fixture.radiusMeters, &flowRelief, &workQueue));

    // Simultaneous Ring-0 scroll (X = 128 m -> 124 m) + local-flow patchRevision bump: scroll strip & flow rect must
    // remain strictly pairwise disjoint in toroidal wrapped texel memory across parallel tile jobs.
    auto updatedFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*flowSnapshot);
    updatedFlow->patchRevision = 2U;
    flowRelief.localFlow = updatedFlow;
    explorer.chartMeters = {124.0, 0.0};
    const auto scrollAndFlowResult =
        updateSurfaceClipmapRings(rings, tracking, explorer, fixture.radiusMeters, &flowRelief, &workQueue);

    std::array<std::vector<std::uint8_t>, surfaceClipmapRingCount> texelWriteCounts{};
    for (auto& counts : texelWriteCounts) {
        counts.assign(static_cast<std::size_t>(surfaceClipmapResolution) * surfaceClipmapResolution, 0U);
    }
    std::size_t duplicateTexelCount = 0U;
    std::size_t uniqueDirtyTexelCount = 0U;
    for (const auto& rectangle : scrollAndFlowResult.dirtyRectangles) {
        auto& counts = texelWriteCounts[rectangle.ringIndex];
        for (std::uint32_t offsetY = 0U; offsetY < rectangle.heightTexels; ++offsetY) {
            const std::uint32_t texelY = (rectangle.originTexelY + offsetY) & surfaceClipmapResolutionMask;
            for (std::uint32_t offsetX = 0U; offsetX < rectangle.widthTexels; ++offsetX) {
                const std::uint32_t texelX = (rectangle.originTexelX + offsetX) & surfaceClipmapResolutionMask;
                auto& counter = counts[static_cast<std::size_t>(texelY) * surfaceClipmapResolution + texelX];
                if (counter == 0U) {
                    ++uniqueDirtyTexelCount;
                } else {
                    ++duplicateTexelCount;
                }
                ++counter;
            }
        }
    }
    if (duplicateTexelCount != 0U || scrollAndFlowResult.updatedTexelCount != uniqueDirtyTexelCount ||
        uniqueDirtyTexelCount == 0U) {
        std::fprintf(stderr,
                     "[clipmap-disjoint] FAILED scroll+flow disjointness (duplicates=%zu unique=%zu reported=%zu)\n",
                     duplicateTexelCount, uniqueDirtyTexelCount, scrollAndFlowResult.updatedTexelCount);
        return false;
    }

    // Verify live bolide craters bake into clipmap elevation + emission and invalidate strictly on ledger/thermal bump.
    SurfaceExplorer bolideExplorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(bolideExplorer, fixture.radiusMeters);
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> bolideRings{};
    SurfaceClipmapTrackingState bolideTracking{};
    auto bolideRelief = std::make_shared<const SurfaceRelief>(fixture.relief);
    static_cast<void>(updateSurfaceClipmapRings(bolideRings, bolideTracking, bolideExplorer, fixture.radiusMeters,
                                                bolideRelief.get(), &workQueue));

    const auto readRingZeroElevationAtOrigin = [&]() noexcept -> float {
        const auto& ringZero = bolideRings[0U];
        const std::uint32_t texelX = static_cast<std::uint32_t>(0) & surfaceClipmapResolutionMask;
        const std::uint32_t texelY = static_cast<std::uint32_t>(0) & surfaceClipmapResolutionMask;
        const std::size_t offset = (static_cast<std::size_t>(texelY) * surfaceClipmapResolution + texelX) * 4U;
        return static_cast<float>(ringZero.baseElevationMeters) +
               decodeHalfBitsToSinglePrecision(ringZero.texelsHalfFloat[offset]);
    };
    const float uncrateredElevation = readRingZeroElevationAtOrigin();
    const bool uncrateredHadEmission = bolideRings[0U].hasEmission;

    const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const auto forecast = makeTestBolideCraterForecast(fixture.siteDirection, 9055U, 28.0f, 8.4f, 2.2f,
                                                       0.5 * std::numbers::pi, 4.0, 263'728.0);

    auto ledger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    ledger->ledgerRevision = 1U;
    ledger->thermalBucketRevision = 1U;
    ledger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 2.0);
    static_cast<void>(ledger->craters.append(
        engine::surfaceBolides::buildPersistentBolideCraterEdit(forecast, fixture.radiusMeters, 290.0, catalog)));

    bolideRelief = attachLiveBolideCraterLedger(bolideRelief, ledger);
    const auto impactClipmapUpdate = updateSurfaceClipmapRings(bolideRings, bolideTracking, bolideExplorer,
                                                               fixture.radiusMeters, bolideRelief.get(), &workQueue);
    const float crateredElevation = readRingZeroElevationAtOrigin();
    const bool crateredHasEmission = bolideRings[0U].hasEmission;

    const auto steadyClipmapUpdate = updateSurfaceClipmapRings(bolideRings, bolideTracking, bolideExplorer,
                                                               fixture.radiusMeters, bolideRelief.get(), &workQueue);

    auto cooledLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*ledger);
    cooledLedger->thermalBucketRevision = 2U;
    // Advance to T + 10,000 s so floor cools to ~529 K (< 540 K invalidation hysteresis and < 650 K emission cutoff),
    // verifying ring.hasEmission extinction refresh clears emission channels completely and stops steady refreshes.
    cooledLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 10'000.0);
    bolideRelief = attachLiveBolideCraterLedger(bolideRelief, cooledLedger);
    const auto cooledClipmapUpdate = updateSurfaceClipmapRings(bolideRings, bolideTracking, bolideExplorer,
                                                               fixture.radiusMeters, bolideRelief.get(), &workQueue);
    const auto postExtinctionSteadyUpdate = updateSurfaceClipmapRings(
        bolideRings, bolideTracking, bolideExplorer, fixture.radiusMeters, bolideRelief.get(), &workQueue);

    const auto& ringZeroTexels = bolideRings[0U].texelsHalfFloat;
    const std::size_t originOffset = 0U;
    const bool originEmissionCleared = ringZeroTexels[originOffset + 1U] == 0U &&
                                       ringZeroTexels[originOffset + 2U] == 0U &&
                                       ringZeroTexels[originOffset + 3U] == 0U;
    if (impactClipmapUpdate.updatedTexelCount == 0U || !(crateredElevation < uncrateredElevation - 1.0f) ||
        uncrateredHadEmission || !crateredHasEmission || steadyClipmapUpdate.updatedTexelCount != 0U ||
        cooledClipmapUpdate.updatedTexelCount == 0U || bolideRings[0U].hasEmission || !originEmissionCleared ||
        postExtinctionSteadyUpdate.updatedTexelCount != 0U) {
        std::fprintf(stderr,
                     "[clipmap-bolide] FAILED live bolide clipmap overlay/extinction (impactTexels=%zu "
                     "steadyTexels=%zu cooledTexels=%zu postExtinctionTexels=%zu uncratered=%.2f cratered=%.2f "
                     "emission=%d->%d->%d originCleared=%d)\n",
                     impactClipmapUpdate.updatedTexelCount, steadyClipmapUpdate.updatedTexelCount,
                     cooledClipmapUpdate.updatedTexelCount, postExtinctionSteadyUpdate.updatedTexelCount,
                     uncrateredElevation, crateredElevation, uncrateredHadEmission ? 1 : 0, crateredHasEmission ? 1 : 0,
                     bolideRings[0U].hasEmission ? 1 : 0, originEmissionCleared ? 1 : 0);
        return false;
    }

    // Verify SurfaceChunkCacheIdentity distinguishes two distinct planets sharing baseRevision == 1.
    auto planetaryOne = std::make_shared<PlanetarySurfaceRelief>(*fixture.relief.planetaryCells);
    planetaryOne->planetSeed = 42U;
    planetaryOne->sourceRunIdentity = 1U;
    planetaryOne->sourceMatterRevision = 10U;
    planetaryOne->sourceCrustalSurfaceRevision = 10U;
    auto planetaryTwo = std::make_shared<PlanetarySurfaceRelief>(*planetaryOne);
    planetaryTwo->planetSeed = 99U;
    planetaryTwo->sourceRunIdentity = 2U;
    SurfaceRelief reliefPlanetOne = fixture.relief;
    reliefPlanetOne.planetaryCells = planetaryOne;
    reliefPlanetOne.sourceRunIdentity = 1U;
    reliefPlanetOne.sourceMatterRevision = 10U;
    SurfaceRelief reliefPlanetTwo = fixture.relief;
    reliefPlanetTwo.planetaryCells = planetaryTwo;
    reliefPlanetTwo.sourceRunIdentity = 2U;
    reliefPlanetTwo.sourceMatterRevision = 10U;
    const auto identityOne = makeSurfaceChunkCacheIdentity(bolideExplorer, fixture.radiusMeters, &reliefPlanetOne);
    const auto identityTwo = makeSurfaceChunkCacheIdentity(bolideExplorer, fixture.radiusMeters, &reliefPlanetTwo);
    if (identityOne == identityTwo) {
        std::fprintf(stderr, "[cache-identity] FAILED: distinct planets aliased SurfaceChunkCacheIdentity\n");
        return false;
    }

    std::printf("  [clipmap+identity] scroll+flow duplicates=0 unique=%zu | bolideDepth=%.2f m emission=%d->%d->%d | "
                "distinctPlanets=1\n",
                uniqueDirtyTexelCount, uncrateredElevation - crateredElevation, uncrateredHadEmission ? 1 : 0,
                crateredHasEmission ? 1 : 0, bolideRings[0U].hasEmission ? 1 : 0);
    return true;
}

// Codex R3 P1 regression: verifies that a shared Delaunay edge bounded by a homogeneous gen-0 triangle and a
// mixed-generation triangle produces identical elevation (<= 1e-12 m), collision column, linear albedo, and
// retained-vs-fresh clipmap texels across warmed opposite-side hints, unhinted lookup, and opposite scroll routes.
[[nodiscard]] bool verifyClipmapAndSurfaceHintInvarianceOnMixedGenerationEdge() {
    constexpr double radiusMeters = 6'371'000.0;
    const auto grid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(4U, radiusMeters, 16U);
    const std::size_t cellCount = grid->totalCellCount;
    std::vector<double> elevations(cellCount, 0.0);
    std::vector<double> temperatures(cellCount, 290.0);
    std::vector<glm::vec3> albedos(cellCount, glm::vec3{0.32f, 0.30f, 0.28f});
    std::vector<float> damages(cellCount, 0.0f);

    auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    catalog->bombardmentSeed = 0x88ULL;
    catalog->referenceGravityMetersPerSecondSquared = 9.81;
    catalog->cellSurfaceGenerationId.assign(cellCount, 0U);
    catalog->cellSurfaceGenerationId[43U] = 1U;
    catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0006F);
    catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    catalog->cellImpactDegradation.assign(cellCount, 0.0F);
    catalog->cellImpactHistoryTracks.assign(cellCount, {});
    catalog->cellMaterialOriginX.resize(cellCount);
    catalog->cellMaterialOriginY.resize(cellCount);
    catalog->cellMaterialOriginZ.resize(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        catalog->cellMaterialOriginX[cellIndex] = static_cast<float>(grid->cellDirections[cellIndex].coordinateX);
        catalog->cellMaterialOriginY[cellIndex] = static_cast<float>(grid->cellDirections[cellIndex].coordinateY);
        catalog->cellMaterialOriginZ[cellIndex] = static_cast<float>(grid->cellDirections[cellIndex].coordinateZ);
    }
    const core::Vector3Double directionA = grid->cellDirections[0U];
    const core::Vector3Double directionB = grid->cellDirections[41U];
    const core::Vector3Double shiftAxis = core::normalizeVector(core::subtractVectors(directionB, directionA));
    const core::Vector3Double shiftedOriginFortyOne =
        core::normalizeVector(core::addVectors(directionB, core::scaleVector(shiftAxis, 2'000.0 / radiusMeters)));
    catalog->cellMaterialOriginX[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateX);
    catalog->cellMaterialOriginY[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateY);
    catalog->cellMaterialOriginZ[41U] = static_cast<float>(shiftedOriginFortyOne.coordinateZ);

    auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, *catalog));
    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(
        grid, radiusMeters, elevations, temperatures, albedos, true, damages, 0x88U, {}, catalog, spatialIndex);
    const SurfaceRelief relief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(planetary)),
        .baseRevision = 1U,
        .revision = 1U,
    };

    const core::Vector3Double edgeQueryCore =
        core::normalizeVector(core::addVectors(core::scaleVector(directionA, 0.7), core::scaleVector(directionB, 0.3)));
    const core::Vector3Double edgeNormalCore = core::normalizeVector(core::computeCrossProduct(directionA, directionB));
    const core::Vector3Double sidePositiveCore =
        core::normalizeVector(core::addVectors(edgeQueryCore, core::scaleVector(edgeNormalCore, 0.125 / radiusMeters)));
    const core::Vector3Double sideNegativeCore = core::normalizeVector(
        core::addVectors(edgeQueryCore, core::scaleVector(edgeNormalCore, -0.125 / radiusMeters)));

    const glm::dvec3 edgeQuery{edgeQueryCore.coordinateX, edgeQueryCore.coordinateY, edgeQueryCore.coordinateZ};
    const glm::dvec3 sidePositive{sidePositiveCore.coordinateX, sidePositiveCore.coordinateY,
                                  sidePositiveCore.coordinateZ};
    const glm::dvec3 sideNegative{sideNegativeCore.coordinateX, sideNegativeCore.coordinateY,
                                  sideNegativeCore.coordinateZ};

    // 1. Warm samplePlanetarySurfaceWithHint from opposite sides (+/- 0.125 m) and compare against unhinted lookup.
    std::uint32_t hintPositive = invalidDelaunayTriangleHint;
    std::uint32_t hintNegative = invalidDelaunayTriangleHint;
    std::uint32_t hintUnhinted = invalidDelaunayTriangleHint;
    static_cast<void>(samplePlanetarySurfaceWithHint(*relief.planetaryCells, sidePositive, hintPositive));
    static_cast<void>(samplePlanetarySurfaceWithHint(*relief.planetaryCells, sideNegative, hintNegative));
    double elevationPositive = 0.0;
    double elevationNegative = 0.0;
    double elevationUnhinted = 0.0;
    const auto samplePositive =
        samplePlanetarySurfaceWithHint(*relief.planetaryCells, edgeQuery, hintPositive, &elevationPositive);
    const auto sampleNegative =
        samplePlanetarySurfaceWithHint(*relief.planetaryCells, edgeQuery, hintNegative, &elevationNegative);
    const auto sampleUnhinted =
        samplePlanetarySurfaceWithHint(*relief.planetaryCells, edgeQuery, hintUnhinted, &elevationUnhinted);
    if (samplePositive.triangleIndex == sampleNegative.triangleIndex ||
        std::abs(elevationPositive - elevationNegative) > 1.0e-12 ||
        std::abs(elevationPositive - elevationUnhinted) > 1.0e-12 || samplePositive.column != sampleNegative.column ||
        samplePositive.column != sampleUnhinted.column ||
        glm::length(samplePositive.matteAlbedoRgb - sampleNegative.matteAlbedoRgb) > 1.0e-6f ||
        glm::length(samplePositive.matteAlbedoRgb - sampleUnhinted.matteAlbedoRgb) > 1.0e-6f) {
        std::fprintf(stderr,
                     "[edge-hint-invariance] FAILED surface sample parity (tri=%u/%u elev=%.6f/%.6f/%.6f "
                     "col=%d/%d/%d albedoDiff=%.6f)\n",
                     samplePositive.triangleIndex, sampleNegative.triangleIndex, elevationPositive, elevationNegative,
                     elevationUnhinted, samplePositive.column.topLayer, sampleNegative.column.topLayer,
                     sampleUnhinted.column.topLayer,
                     glm::length(samplePositive.matteAlbedoRgb - sampleNegative.matteAlbedoRgb));
        return false;
    }

    // 2. Place edgeQuery directly at Ring-0 texel (0, 0) center ((2 m, 2 m)) and compare fresh init vs west->east
    //    retained scroll vs east->west retained scroll at 50 m altitude, 2,000 m/s flight velocity.
    SurfaceExplorer baseExplorer = placeSurfaceExplorer(edgeQuery);
    const glm::dvec2 ringZeroTexelCenterMeters{0.5 * surfaceClipmapTexelSpacingsMeters[0U],
                                               0.5 * surfaceClipmapTexelSpacingsMeters[0U]};
    const glm::dvec3 shiftedOriginUp =
        glm::normalize(edgeQuery - (ringZeroTexelCenterMeters.x / radiusMeters) * baseExplorer.east -
                       (ringZeroTexelCenterMeters.y / radiusMeters) * baseExplorer.south);
    baseExplorer = placeSurfaceExplorer(shiftedOriginUp);
    baseExplorer.flying = true;
    baseExplorer.altitudeMeters = 50.0;
    baseExplorer.lastObservedFlightVelocityMetersPerSecond = {2'000.0, 0.0};

    core::WorkQueue workQueue(4U);
    const auto evaluateClipmapRoute = [&](double initialEastMeters) {
        std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> rings{};
        SurfaceClipmapTrackingState tracking{};
        SurfaceExplorer routeExplorer = baseExplorer;
        routeExplorer.chartMeters = {initialEastMeters, 0.0};
        static_cast<void>(updateSurfaceClipmapRings(rings, tracking, routeExplorer, radiusMeters, &relief, &workQueue));
        if (initialEastMeters != 0.0) {
            routeExplorer.chartMeters = {0.0, 0.0};
            static_cast<void>(
                updateSurfaceClipmapRings(rings, tracking, routeExplorer, radiusMeters, &relief, &workQueue));
        }
        return rings[0U];
    };

    const auto ringDirect = evaluateClipmapRoute(0.0);
    const auto ringFromWest = evaluateClipmapRoute(-4.0);
    const auto ringFromEast = evaluateClipmapRoute(4.0);
    const float heightDirect = static_cast<float>(ringDirect.baseElevationMeters) +
                               decodeHalfBitsToSinglePrecision(ringDirect.texelsHalfFloat[0U]);
    const float heightFromWest = static_cast<float>(ringFromWest.baseElevationMeters) +
                                 decodeHalfBitsToSinglePrecision(ringFromWest.texelsHalfFloat[0U]);
    const float heightFromEast = static_cast<float>(ringFromEast.baseElevationMeters) +
                                 decodeHalfBitsToSinglePrecision(ringFromEast.texelsHalfFloat[0U]);
    const bool albedoMatches = ringDirect.albedoRgba8[0U] == ringFromWest.albedoRgba8[0U] &&
                               ringDirect.albedoRgba8[1U] == ringFromWest.albedoRgba8[1U] &&
                               ringDirect.albedoRgba8[2U] == ringFromWest.albedoRgba8[2U] &&
                               ringDirect.albedoRgba8[0U] == ringFromEast.albedoRgba8[0U] &&
                               ringDirect.albedoRgba8[1U] == ringFromEast.albedoRgba8[1U] &&
                               ringDirect.albedoRgba8[2U] == ringFromEast.albedoRgba8[2U];
    if (std::abs(heightDirect - heightFromWest) > 1.0e-3f || std::abs(heightDirect - heightFromEast) > 1.0e-3f ||
        !albedoMatches) {
        std::fprintf(stderr,
                     "[edge-hint-invariance] FAILED clipmap route parity (direct=%.6f fromWest=%.6f fromEast=%.6f "
                     "albedoMatch=%d)\n",
                     heightDirect, heightFromWest, heightFromEast, albedoMatches ? 1 : 0);
        return false;
    }

    std::printf("  [edge-hint-invariance] tri=%u/%u elev=%.6f m col=%d | clipmap(direct=%.4f west=%.4f east=%.4f)\n",
                samplePositive.triangleIndex, sampleNegative.triangleIndex, elevationPositive,
                samplePositive.column.topLayer, heightDirect, heightFromWest, heightFromEast);
    return true;
}

[[nodiscard]] bool verifySurfaceRendererFailedSubmissionRecovery(render::device::GraphicsDevice& graphicsDevice,
                                                                 HighReliefColumnFixture& fixture) {
    SDL_GPUDevice* device = graphicsDevice.deviceHandle();
    if (device == nullptr) {
        return false;
    }

    constexpr std::uint32_t widthPixels = 160U;
    constexpr std::uint32_t heightPixels = 96U;
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }

    PlanetSurfaceRenderer renderer;
    SpaceSkyTextures skyTextures;
    if (!renderer.initialize(graphicsDevice) || !skyTextures.initialize(graphicsDevice)) {
        skyTextures.release();
        renderer.release();
        return false;
    }

    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, fixture.radiusMeters);
    explorer.flying = true;
    explorer.altitudeMeters = 24.0;
    explorer.pitchRadians = -1.25;
    explorer.yawRadians = 0.0;

    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);

    const auto catalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const auto forecast = makeTestBolideCraterForecast(fixture.siteDirection, 9101U, 14.0f, 4.2f, 1.1f,
                                                       0.25 * std::numbers::pi, 2.0, 32'966.0);

    auto hotLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    hotLedger->ledgerRevision = 1U;
    hotLedger->thermalBucketRevision = 1U;
    hotLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 60.0);
    if (!hotLedger->craters.append(
            engine::surfaceBolides::buildPersistentBolideCraterEdit(forecast, fixture.radiusMeters, 290.0, catalog))) {
        skyTextures.release();
        renderer.release();
        return false;
    }

    auto coldLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*hotLedger);
    coldLedger->thermalBucketRevision = 2U;
    coldLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 10'000.0);

    // Offset flow patch onto the east side of the crater so both static (west crater) and dynamic (east crater)
    // GPU geometry buffers carry incandescent crater geometry that extinguishes across the same thermal step.
    auto flowSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    const glm::dvec3 flowCenterDirection =
        computeSurfaceChartDirection(explorer, glm::dvec2{8.0, 0.0}, fixture.radiusMeters);
    const SurfaceExplorer flowFrame = placeSurfaceExplorer(flowCenterDirection);
    flowSnapshot->centerDirectionUnit = flowFrame.up;
    flowSnapshot->eastAxisUnit = flowFrame.east;
    flowSnapshot->southAxisUnit = flowFrame.south;
    flowSnapshot->planetRadiusMeters = fixture.radiusMeters;
    flowSnapshot->gridSideCells = 6U;
    flowSnapshot->cellSpacingMeters = 2.0;
    flowSnapshot->halfExtentMeters = 6.0;
    flowSnapshot->edgeBlendMarginMeters = 4.0;
    flowSnapshot->minimumNormalDot = std::cos(16.0 / fixture.radiusMeters);
    flowSnapshot->hasActiveMobileFlow = true;
    flowSnapshot->ambientOnly = false;
    flowSnapshot->ambientSkinTemperatureKelvin = 290.0;
    flowSnapshot->patchRevision = 1U;
    const std::size_t flowCellCount =
        static_cast<std::size_t>(flowSnapshot->gridSideCells) * flowSnapshot->gridSideCells;
    flowSnapshot->surfaceElevationMeters.assign(flowCellCount, 100.0);
    flowSnapshot->mobileDepthMeters.assign(flowCellCount, 0.5f);
    flowSnapshot->temperatureKelvin.assign(flowCellCount, 320.0f);
    flowSnapshot->matteAlbedoRgb.assign(flowCellCount, glm::vec3{0.18f, 0.18f, 0.20f});

    auto baseRelief = std::make_shared<const SurfaceRelief>(fixture.relief);
    auto hotRelief = attachLocalSurfaceFlowSnapshot(attachLiveBolideCraterLedger(baseRelief, hotLedger), flowSnapshot);
    auto coldRelief =
        attachLocalSurfaceFlowSnapshot(attachLiveBolideCraterLedger(baseRelief, coldLedger), flowSnapshot);

    PresentedFrame frame;
    SDL_GPUTexture* colorTarget = frame.prepare(device, graphicsDevice.swapchainFormat(), widthPixels, heightPixels);
    if (colorTarget == nullptr) {
        skyTextures.release();
        renderer.release();
        return false;
    }

    PlanetSurfaceDrawOptions options{};
    options.exposureAdaptationDeltaSeconds = 0.0f;
    options.depthTargetWidthPixels = widthPixels;
    options.depthTargetHeightPixels = heightPixels;
    const SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(-explorer.up);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    const auto runSurfaceFrame = [&](PlanetSurfaceRenderer& targetRenderer, const SurfaceExplorer& activeExplorer,
                                     const SurfaceChunkStream& activeStream, const SurfaceRelief& activeRelief,
                                     bool cancelSubmission, PresentedFrame::Surface* captureOut) -> bool {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        const bool drawn =
            targetRenderer.draw(commands, colorTarget, depthTarget, skyTextures, activeExplorer, activeStream,
                                fixture.radiusMeters, aspectRatio, skyLayout, &activeRelief, options);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commands);
            targetRenderer.finishSubmission(false);
            return false;
        }
        if (cancelSubmission) {
            SDL_CancelGPUCommandBuffer(commands);
            targetRenderer.finishSubmission(false);
            return true;
        }
        const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
        targetRenderer.finishSubmission(submitted);
        if (!submitted) {
            return false;
        }
        if (captureOut != nullptr) {
            frame.publish({});
            *captureOut = frame.download();
            if (!*captureOut || (*captureOut)->format != SDL_PIXELFORMAT_RGB24) {
                return false;
            }
        }
        return true;
    };

    const auto surfacesMatchPixelExact = [](const PresentedFrame::Surface& first, const PresentedFrame::Surface& second,
                                            const char* label) noexcept -> bool {
        if (!first || !second || first->w != second->w || first->h != second->h) {
            return false;
        }
        std::size_t mismatchPixelCount = 0U;
        int maximumChannelDelta = 0;
        int firstMismatchColumn = -1;
        int firstMismatchRow = -1;
        std::uint8_t firstRgb[3]{};
        std::uint8_t secondRgb[3]{};
        for (int row = 0; row < first->h; ++row) {
            const auto* firstRow = static_cast<const std::uint8_t*>(first->pixels) + row * first->pitch;
            const auto* secondRow = static_cast<const std::uint8_t*>(second->pixels) + row * second->pitch;
            for (int column = 0; column < first->w; ++column) {
                const int deltaRed =
                    std::abs(static_cast<int>(firstRow[column * 3 + 0]) - static_cast<int>(secondRow[column * 3 + 0]));
                const int deltaGreen =
                    std::abs(static_cast<int>(firstRow[column * 3 + 1]) - static_cast<int>(secondRow[column * 3 + 1]));
                const int deltaBlue =
                    std::abs(static_cast<int>(firstRow[column * 3 + 2]) - static_cast<int>(secondRow[column * 3 + 2]));
                const int pixelDelta = std::max({deltaRed, deltaGreen, deltaBlue});
                if (pixelDelta != 0) {
                    if (mismatchPixelCount == 0U) {
                        firstMismatchColumn = column;
                        firstMismatchRow = row;
                        std::memcpy(firstRgb, firstRow + column * 3, 3U);
                        std::memcpy(secondRgb, secondRow + column * 3, 3U);
                    }
                    ++mismatchPixelCount;
                    maximumChannelDelta = std::max(maximumChannelDelta, pixelDelta);
                }
            }
        }
        if (mismatchPixelCount != 0U) {
            std::fprintf(stderr,
                         "[submit-retry] %s pixel mismatch: count=%zu maxDelta=%d first=(%d,%d) "
                         "recovered=(%u,%u,%u) fresh=(%u,%u,%u)\n",
                         label, mismatchPixelCount, maximumChannelDelta, firstMismatchColumn, firstMismatchRow,
                         firstRgb[0], firstRgb[1], firstRgb[2], secondRgb[0], secondRgb[1], secondRgb[2]);
            return false;
        }
        return true;
    };

    const auto renderFreshControlImage = [&](const SurfaceExplorer& activeExplorer,
                                             const SurfaceChunkStream& activeStream, const SurfaceRelief& activeRelief,
                                             PresentedFrame::Surface& captureOut) -> bool {
        PlanetSurfaceRenderer freshRenderer;
        if (!freshRenderer.initialize(graphicsDevice)) {
            return false;
        }
        const bool drawn =
            runSurfaceFrame(freshRenderer, activeExplorer, activeStream, activeRelief, false, &captureOut);
        freshRenderer.release();
        return drawn;
    };

    PresentedFrame::Surface hotImage{nullptr, SDL_DestroySurface};
    const bool hotDrawn = runSurfaceFrame(renderer, explorer, stream, *hotRelief, false, &hotImage);
    const std::size_t hotUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t dynamicChunkCount = renderer.dynamicFlowChunkCount();
    const PatchColorStatistics hotCenter =
        hotImage
            ? measureSurfacePatchColor(*hotImage, 0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels))
            : PatchColorStatistics{};

    const bool steadyHotDrawn = hotDrawn && runSurfaceFrame(renderer, explorer, stream, *hotRelief, false, nullptr);
    const std::size_t steadyHotUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t steadyHotClipmapTexels = renderer.lastClipmapUpdatedTexelCount();

    const bool failedColdDrawn =
        steadyHotDrawn && runSurfaceFrame(renderer, explorer, stream, *coldRelief, true, nullptr);
    const std::size_t failedColdUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t failedColdStaticRemeshed = renderer.lastRemeshedStaticChunkCount();
    const std::size_t failedColdDynamicRemeshed = renderer.lastRemeshedDynamicChunkCount();

    PresentedFrame::Surface recoveredImage{nullptr, SDL_DestroySurface};
    const bool retryColdDrawn =
        failedColdDrawn && runSurfaceFrame(renderer, explorer, stream, *coldRelief, false, &recoveredImage);
    const std::size_t retryColdUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t retryColdClipmapTexels = renderer.lastClipmapUpdatedTexelCount();

    const bool postRecoverySteadyDrawn =
        retryColdDrawn && runSurfaceFrame(renderer, explorer, stream, *coldRelief, false, nullptr);
    const std::size_t postRecoverySteadyUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t postRecoverySteadyClipmapTexels = renderer.lastClipmapUpdatedTexelCount();

    // Render a fresh cold control with a brand-new PlanetSurfaceRenderer so pixel comparison requires zero thresholds.
    PresentedFrame::Surface freshColdImage{nullptr, SDL_DestroySurface};
    const bool freshColdDrawn = renderFreshControlImage(explorer, stream, *coldRelief, freshColdImage);
    const PatchColorStatistics freshColdCenter =
        freshColdImage ? measureSurfacePatchColor(*freshColdImage, 0, 0, static_cast<int>(widthPixels),
                                                  static_cast<int>(heightPixels))
                       : PatchColorStatistics{};
    const bool recoveredMatchesFreshColdPixelExact =
        surfacesMatchPixelExact(recoveredImage, freshColdImage, "cold-retry");

    // Cancel a frame that mutates the persistent GPU arena, then shift camera yaw/position so the retry frame draws a
    // different visible chunk set overlapping the cancelled chunks plus >= 1 newly streamed chunk.
    SurfaceExplorer shiftedCancelledExplorer = explorer;
    shiftedCancelledExplorer.yawRadians = 0.55;
    shiftedCancelledExplorer.pitchRadians = -0.55;
    shiftedCancelledExplorer.chartMeters += glm::dvec2{24.0, 0.0};
    SurfaceChunkStream shiftedCancelledStream{};
    updateSurfaceChunkStream(shiftedCancelledStream, shiftedCancelledExplorer.chartMeters,
                             shiftedCancelledExplorer.altitudeMeters);
    const bool shiftedCancelledDrawn =
        postRecoverySteadyDrawn &&
        runSurfaceFrame(renderer, shiftedCancelledExplorer, shiftedCancelledStream, *coldRelief, true, nullptr);
    const std::size_t shiftedCancelledUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t shiftedCancelledStaticRemeshed = renderer.lastRemeshedStaticChunkCount();

    SurfaceExplorer shiftedRetryExplorer = shiftedCancelledExplorer;
    shiftedRetryExplorer.yawRadians = 0.72;
    shiftedRetryExplorer.chartMeters += glm::dvec2{8.0, 4.0};
    SurfaceChunkStream shiftedRetryStream{};
    updateSurfaceChunkStream(shiftedRetryStream, shiftedRetryExplorer.chartMeters, shiftedRetryExplorer.altitudeMeters);
    PresentedFrame::Surface shiftedRecoveredImage{nullptr, SDL_DestroySurface};
    const bool shiftedRetryDrawn =
        shiftedCancelledDrawn &&
        runSurfaceFrame(renderer, shiftedRetryExplorer, shiftedRetryStream, *coldRelief, false, &shiftedRecoveredImage);
    const std::size_t shiftedRetryUploadBytes = renderer.lastUploadedGeometryBytes();
    const std::size_t shiftedRetryStaticRemeshed = renderer.lastRemeshedStaticChunkCount();
    const bool postShiftedSteadyDrawn =
        shiftedRetryDrawn &&
        runSurfaceFrame(renderer, shiftedRetryExplorer, shiftedRetryStream, *coldRelief, false, nullptr);
    const std::size_t postShiftedSteadyUploadBytes = renderer.lastUploadedGeometryBytes();
    PresentedFrame::Surface freshShiftedImage{nullptr, SDL_DestroySurface};
    const bool freshShiftedDrawn =
        renderFreshControlImage(shiftedRetryExplorer, shiftedRetryStream, *coldRelief, freshShiftedImage);
    const bool shiftedMatchesFreshPixelExact =
        surfacesMatchPixelExact(shiftedRecoveredImage, freshShiftedImage, "shifted-retry");

    // Directly verify persistent GPU arena transaction rollback, spurious-replay elimination, and roof validation.
    const auto makeValidHeightfieldChunk = [](std::uint64_t revision, float westMeters) {
        CachedSurfaceChunkGeometry chunk{};
        chunk.roofKind = SurfaceChunkRoofKind::Heightfield;
        chunk.geometryRevision = revision;
        chunk.heightfieldRoofWords.assign(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
        chunk.heightfieldRoofWords[0U] = {westMeters, 0.0f, 8.0f, 0.0f};
        return chunk;
    };
    const CachedSurfaceChunkGeometry arenaChunkOne = makeValidHeightfieldChunk(101U, 0.0f);
    const CachedSurfaceChunkGeometry arenaChunkTwo = makeValidHeightfieldChunk(102U, 8.0f);
    const CachedSurfaceChunkGeometry arenaChunkThree = makeValidHeightfieldChunk(103U, 16.0f);
    const CachedSurfaceChunkGeometry arenaChunkFour = makeValidHeightfieldChunk(104U, 24.0f);
    CachedSurfaceChunkGeometry malformedHeightfieldChunk = arenaChunkOne;
    malformedHeightfieldChunk.heightfieldRoofWords.resize(10U);
    CachedSurfaceChunkGeometry malformedWaterSurfaceChunk{};
    malformedWaterSurfaceChunk.roofKind = SurfaceChunkRoofKind::Uniform;
    malformedWaterSurfaceChunk.geometryRevision = 105U;
    malformedWaterSurfaceChunk.waterSurfaceWords.resize(10U);
    const std::array<const CachedSurfaceChunkGeometry*, 1U> malformedHeightfieldSpan{&malformedHeightfieldChunk};
    const std::array<const CachedSurfaceChunkGeometry*, 1U> malformedWaterSpan{&malformedWaterSurfaceChunk};
    const bool rejectedMalformedRoofs = !canUploadSurfaceChunksViaPersistentArena(malformedHeightfieldSpan) &&
                                        !canUploadSurfaceChunksViaPersistentArena(malformedWaterSpan);

    SurfaceGeometryGpuBuffer arenaBuffer{};
    const auto runArenaUpload = [&](std::span<const CachedSurfaceChunkGeometry* const> chunkSpan, bool cancelUpload,
                                    std::size_t& uploadedBytesOut, bool& pendingMutationBeforeFinishOut,
                                    std::size_t& residentCountBeforeFinishOut) -> bool {
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(device);
        if (commands == nullptr) {
            return false;
        }
        const bool uploaded =
            uploadCachedSurfaceChunksToGpuBuffer(device, commands, arenaBuffer, chunkSpan, uploadedBytesOut);
        pendingMutationBeforeFinishOut = arenaBuffer.arenaState.hasPendingArenaMutation;
        residentCountBeforeFinishOut = arenaBuffer.arenaState.residentSlots.size();
        if (!uploaded || cancelUpload) {
            SDL_CancelGPUCommandBuffer(commands);
            finishSurfaceGeometryGpuBufferSubmission(arenaBuffer, false);
            return uploaded;
        }
        const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
        finishSurfaceGeometryGpuBufferSubmission(arenaBuffer, submitted);
        return submitted;
    };

    const std::array<const CachedSurfaceChunkGeometry*, 2U> initialArenaChunks{&arenaChunkOne, &arenaChunkTwo};
    const std::array<const CachedSurfaceChunkGeometry*, 3U> cancelledArenaChunks{&arenaChunkOne, &arenaChunkTwo,
                                                                                 &arenaChunkThree};
    const std::array<const CachedSurfaceChunkGeometry*, 4U> recoveredArenaChunks{&arenaChunkOne, &arenaChunkTwo,
                                                                                 &arenaChunkThree, &arenaChunkFour};
    std::size_t initialArenaBytes = 0U;
    std::size_t identicalReuploadBytes = 0U;
    std::size_t cancelledDeltaBytes = 0U;
    std::size_t recoveredArenaBytes = 0U;
    bool initialPendingMutation = false;
    bool identicalPendingMutation = false;
    bool cancelledPendingMutation = false;
    bool recoveredPendingMutation = false;
    std::size_t initialResidentBefore = 0U;
    std::size_t identicalResidentBefore = 0U;
    std::size_t cancelledResidentBefore = 0U;
    std::size_t recoveredResidentBefore = 0U;

    const bool arenaInitialSucceeded =
        runArenaUpload(initialArenaChunks, false, initialArenaBytes, initialPendingMutation, initialResidentBefore) &&
        initialPendingMutation && initialResidentBefore == 2U && arenaBuffer.arenaState.residentSlots.size() == 2U &&
        !arenaBuffer.arenaState.hasPendingArenaMutation && !arenaBuffer.arenaState.requiresFullRebuild &&
        !arenaBuffer.arenaState.hasLastUploadRecord;
    const bool arenaNoSpuriousReplay = arenaInitialSucceeded &&
                                       runArenaUpload(initialArenaChunks, false, identicalReuploadBytes,
                                                      identicalPendingMutation, identicalResidentBefore) &&
                                       !identicalPendingMutation && identicalReuploadBytes < initialArenaBytes &&
                                       arenaBuffer.arenaState.residentSlots.size() == 2U &&
                                       !arenaBuffer.arenaState.hasLastUploadRecord;
    const bool arenaRollbackCleared =
        arenaNoSpuriousReplay &&
        runArenaUpload(cancelledArenaChunks, true, cancelledDeltaBytes, cancelledPendingMutation,
                       cancelledResidentBefore) &&
        cancelledPendingMutation && cancelledResidentBefore == 3U && arenaBuffer.arenaState.residentSlots.empty() &&
        arenaBuffer.arenaState.requiresFullRebuild && !arenaBuffer.arenaState.hasPendingArenaMutation &&
        !arenaBuffer.arenaState.hasLastUploadRecord;
    const bool arenaFullRecoverySucceeded =
        arenaRollbackCleared &&
        runArenaUpload(recoveredArenaChunks, false, recoveredArenaBytes, recoveredPendingMutation,
                       recoveredResidentBefore) &&
        recoveredPendingMutation && recoveredResidentBefore == 4U && recoveredArenaBytes > cancelledDeltaBytes &&
        arenaBuffer.arenaState.residentSlots.size() == 4U && !arenaBuffer.arenaState.requiresFullRebuild &&
        !arenaBuffer.arenaState.hasPendingArenaMutation && !arenaBuffer.arenaState.hasLastUploadRecord;
    releaseSurfaceGeometryGpuBuffer(device, arenaBuffer);

    skyTextures.release();
    renderer.release();

    const bool passed =
        hotDrawn && hotUploadBytes > 0U && dynamicChunkCount > 0U &&
        hotCenter.meanRed > freshColdCenter.meanRed + 25.0 && steadyHotDrawn && steadyHotUploadBytes == 0U &&
        steadyHotClipmapTexels == 0U && failedColdDrawn && failedColdUploadBytes > 0U &&
        failedColdStaticRemeshed > 0U && failedColdDynamicRemeshed > 0U && retryColdDrawn &&
        retryColdUploadBytes >= failedColdUploadBytes && retryColdClipmapTexels > 0U && freshColdDrawn &&
        recoveredMatchesFreshColdPixelExact && postRecoverySteadyDrawn && postRecoverySteadyUploadBytes == 0U &&
        postRecoverySteadyClipmapTexels == 0U && shiftedCancelledDrawn && shiftedCancelledUploadBytes > 0U &&
        shiftedCancelledStaticRemeshed > 0U && shiftedRetryDrawn && shiftedRetryUploadBytes > 0U &&
        shiftedRetryStaticRemeshed > 0U && postShiftedSteadyDrawn && postShiftedSteadyUploadBytes == 0U &&
        freshShiftedDrawn && shiftedMatchesFreshPixelExact && rejectedMalformedRoofs && arenaFullRecoverySucceeded;
    std::printf("  [submit-retry] hotBytes=%zu dynChunks=%zu hotRed=%.1f coldRed=%.2f | steadyHot=%zu | "
                "failedCold=%zu (static=%zu dyn=%zu) | retryBytes=%zu retryClipmap=%zu pixelExact=%d | "
                "postSteady=%zu/%zu | shiftedCancel=%zu(remesh=%zu) shiftedRetry=%zu(remesh=%zu) pixelExact=%d | "
                "arenaDirect=%d/%d/%d/%d\n",
                hotUploadBytes, dynamicChunkCount, hotCenter.meanRed, freshColdCenter.meanRed, steadyHotUploadBytes,
                failedColdUploadBytes, failedColdStaticRemeshed, failedColdDynamicRemeshed, retryColdUploadBytes,
                retryColdClipmapTexels, recoveredMatchesFreshColdPixelExact ? 1 : 0, postRecoverySteadyUploadBytes,
                postRecoverySteadyClipmapTexels, shiftedCancelledUploadBytes, shiftedCancelledStaticRemeshed,
                shiftedRetryUploadBytes, shiftedRetryStaticRemeshed, shiftedMatchesFreshPixelExact ? 1 : 0,
                rejectedMalformedRoofs ? 1 : 0, arenaNoSpuriousReplay ? 1 : 0, arenaRollbackCleared ? 1 : 0,
                arenaFullRecoverySucceeded ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[submit-retry] PlanetSurfaceRenderer failed-submission recovery FAILED.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyHeightfieldCompactionAndCachingContracts() {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::vector<double> elevations(grid->totalCellCount, 12.0);
    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, true);
    planetary.isUniformElevation = false;

    const SurfaceExplorer explorer = placeSurfaceExplorer({0.0, 0.0, 1.0});
    const glm::vec4 localChunk{0.0f, 0.0f, 32.0f, 0.0f};
    LocalSurfaceFlowSnapshot waterFlow{};
    waterFlow.fluidKind = SurfaceFlowFluidKind::Water;
    waterFlow.planetRadiusMeters = radiusMeters;
    waterFlow.gridSideCells = 8U;
    waterFlow.cellSpacingMeters = 8.0;
    waterFlow.halfExtentMeters = 32.0;
    waterFlow.centerDirectionUnit = {0.0, 0.0, 1.0};
    waterFlow.eastAxisUnit = explorer.east;
    waterFlow.southAxisUnit = explorer.south;
    waterFlow.minimumNormalDot = 0.99;
    waterFlow.hasActiveMobileFlow = true;
    waterFlow.patchRevision = 1U;
    const SurfaceRelief baseContractRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(planetary),
        .baseRevision = 1U,
        .revision = 1U,
    };
    const bool cacheableContinuousWater = canCacheDynamicContinuousHeightfield(
        baseContractRelief, baseContractRelief.planetaryCells.get(), waterFlow, localChunk, explorer, radiusMeters);

    // 2. Verify compact 239-word heightfield record and encodedEdgeFlags decoupling across chunk.w shifts.
    SurfaceChunkGeometryCache chunkCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t firstRemeshed = 0U;
    std::size_t shiftedEdgeRemeshed = 0U;
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&localChunk, 1U}, explorer, radiusMeters,
                                   &baseContractRelief, nullptr, resolvedEntries, firstRemeshed);
    const std::size_t bakedWordCount = resolvedEntries.empty() ? 0U : resolvedEntries[0U]->heightfieldRoofWords.size();
    const glm::vec4 shiftedEdgeChunk{0.0f, 0.0f, 32.0f, 5.0f};
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&shiftedEdgeChunk, 1U}, explorer, radiusMeters,
                                   &baseContractRelief, nullptr, resolvedEntries, shiftedEdgeRemeshed);
    const float updatedHeaderEdgeFlags =
        (!resolvedEntries.empty() && !resolvedEntries[0U]->heightfieldRoofWords.empty())
            ? resolvedEntries[0U]->heightfieldRoofWords[0U].w
            : -1.0f;

    // 3. Verify cached magma-crust fast path matches reference evaluateMagmaOceanCrust across near and far LOD filters.
    double maximumMagmaElevationDifference = 0.0;
    float maximumMagmaTemperatureDifference = 0.0f;
    float maximumMagmaAlbedoDifference = 0.0f;
    const std::array<double, 6U> testFilters{0.25, 0.50, 1.0, 2.0, 600.0, 1024.0};
    const glm::dvec3 sampleDirection = glm::normalize(glm::dvec3{0.23, 0.41, 0.88});
    constexpr std::uint64_t crustSeed = 0x123456789ABCDEF0ULL;
    const glm::vec3 baseAlbedo{0.18f, 0.14f, 0.12f};
    bool farLevelOfDetailValidMaskRetainsElevationScalesOnly = true;
    for (const double filterWidth : testFilters) {
        const auto cachedHits = precomputeMagmaCrustVoronoiHits(sampleDirection, radiusMeters, crustSeed, filterWidth);
        if (filterWidth >= 600.0 && cachedHits.validScaleMask != 0b0011U) {
            farLevelOfDetailValidMaskRetainsElevationScalesOnly = false;
        }
        const MagmaOceanCrustQuery referenceQuery{
            .surfaceDirectionUnit = sampleDirection,
            .planetRadiusMeters = radiusMeters,
            .bulkTemperatureKelvin = 1950.0,
            .solidusTemperatureKelvin = 1350.0,
            .liquidusTemperatureKelvin = 1850.0,
            .mobileDepthMeters = 6.0,
            .liquidMassFraction = 0.92,
            .meltPercolationThreshold = 0.40,
            .elapsedSeconds = 37.5,
            .filterWidthMeters = filterWidth,
            .worldCrustSeed = crustSeed,
            .hasNearbyMoltenFluid = false,
        };
        const MagmaOceanCrustSample reference = evaluateMagmaOceanCrust(referenceQuery, baseAlbedo);
        double fastElevation = 100.0;
        float fastTemperature = 1950.0f;
        glm::vec3 fastAlbedo = baseAlbedo;
        const bool applied = applyCachedMagmaCrustToSurfaceValues(
            cachedHits, sampleDirection, radiusMeters, crustSeed, filterWidth, 1950.0, 1350.0, 1850.0, 6.0, 0.92, 0.40,
            37.5, false, fastElevation, fastTemperature, fastAlbedo);
        const double fastElevationOnly = evaluateCachedMagmaCrustElevationDelta(cachedHits, 1950.0, 1350.0, 1850.0, 6.0,
                                                                                0.92, 0.40, 37.5, filterWidth, false);
        if (!applied) {
            maximumMagmaElevationDifference = 1.0e9;
        }
        maximumMagmaElevationDifference = std::max({maximumMagmaElevationDifference,
                                                    std::abs((fastElevation - 100.0) - reference.elevationDeltaMeters),
                                                    std::abs(fastElevationOnly - reference.elevationDeltaMeters)});
        maximumMagmaTemperatureDifference =
            std::max(maximumMagmaTemperatureDifference, std::abs(fastTemperature - reference.surfaceTemperatureKelvin));
        const glm::vec3 albedoDifference = glm::abs(fastAlbedo - reference.matteAlbedoRgb);
        maximumMagmaAlbedoDifference =
            std::max({maximumMagmaAlbedoDifference, albedoDifference.r, albedoDifference.g, albedoDifference.b});
    }
    const auto farCollarHits = precomputeMagmaCrustVoronoiHits(sampleDirection, radiusMeters, crustSeed, 600.0);
    const MagmaOceanCrustQuery farCollarQuery{
        .surfaceDirectionUnit = sampleDirection,
        .planetRadiusMeters = radiusMeters,
        .bulkTemperatureKelvin = 1200.0,
        .solidusTemperatureKelvin = 1350.0,
        .liquidusTemperatureKelvin = 1850.0,
        .mobileDepthMeters = 0.0,
        .liquidMassFraction = 0.0,
        .meltPercolationThreshold = 0.40,
        .elapsedSeconds = 37.5,
        .filterWidthMeters = 600.0,
        .worldCrustSeed = crustSeed,
        .hasNearbyMoltenFluid = true,
    };
    const MagmaOceanCrustSample farCollarReference = evaluateMagmaOceanCrust(farCollarQuery, baseAlbedo);
    double farCollarElevation = 100.0;
    float farCollarTemperature = 1200.0f;
    glm::vec3 farCollarAlbedo = baseAlbedo;
    const bool farCollarApplied = applyCachedMagmaCrustToSurfaceValues(
        farCollarHits, sampleDirection, radiusMeters, crustSeed, 600.0, 1200.0, 1350.0, 1850.0, 0.0, 0.0, 0.40, 37.5,
        true, farCollarElevation, farCollarTemperature, farCollarAlbedo);
    const bool farCollarParity = farLevelOfDetailValidMaskRetainsElevationScalesOnly &&
                                 farCollarHits.validScaleMask == 0b0011U && farCollarApplied &&
                                 farCollarTemperature < 1200.0f && farCollarElevation == 100.0 &&
                                 farCollarTemperature == farCollarReference.surfaceTemperatureKelvin &&
                                 farCollarAlbedo == farCollarReference.matteAlbedoRgb;

    // 4. Verify Water clipmap skips sub-1.5 m wave revisions and routine 128 m anchor shifts, refreshing on >= 1.5 m
    //    surge.
    auto waterSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>(waterFlow);
    const std::size_t flowCells = static_cast<std::size_t>(waterSnapshot->gridSideCells) * waterSnapshot->gridSideCells;
    waterSnapshot->surfaceElevationMeters.assign(flowCells, 12.0);
    waterSnapshot->temperatureKelvin.assign(flowCells, 288.0f);
    waterSnapshot->bulkTemperatureKelvin.assign(flowCells, 288.0f);
    waterSnapshot->liquidMassFraction.assign(flowCells, 1.0f);
    waterSnapshot->mobileDepthMeters.assign(flowCells, 4.0f);
    waterSnapshot->accretedBedThicknessMeters.assign(flowCells, 0.0f);
    waterSnapshot->matteAlbedoRgb.assign(flowCells, glm::vec3{0.05f, 0.10f, 0.16f});
    waterSnapshot->initialWaterMask.assign(flowCells, 1U);
    waterSnapshot->minimumElevationMeters = 12.0;
    waterSnapshot->maximumElevationMeters = 12.2;
    waterSnapshot->peakWaveHeightMeters = 0.2;
    SurfaceRelief waterClipmapRelief = baseContractRelief;
    waterClipmapRelief.localFlow = waterSnapshot;
    std::array<SurfaceClipmapRingState, surfaceClipmapRingCount> rings{};
    SurfaceClipmapTrackingState tracking{};
    static_cast<void>(updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &waterClipmapRelief, nullptr));
    auto mildWaveSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>(*waterSnapshot);
    mildWaveSnapshot->patchRevision = 2U;
    mildWaveSnapshot->maximumElevationMeters = 12.45;
    mildWaveSnapshot->peakWaveHeightMeters = 0.45;
    waterClipmapRelief.localFlow = mildWaveSnapshot;
    const SurfaceClipmapUpdateResult mildWaveResult =
        updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &waterClipmapRelief, nullptr);
    auto anchorShiftSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>(*mildWaveSnapshot);
    anchorShiftSnapshot->patchRevision = 3U;
    anchorShiftSnapshot->centerDirectionUnit = glm::normalize(explorer.up + explorer.east * (128.0 / radiusMeters));
    waterClipmapRelief.localFlow = anchorShiftSnapshot;
    const SurfaceClipmapUpdateResult anchorShiftResult =
        updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &waterClipmapRelief, nullptr);
    auto surgeSnapshot = std::make_shared<LocalSurfaceFlowSnapshot>(*anchorShiftSnapshot);
    surgeSnapshot->patchRevision = 4U;
    surgeSnapshot->maximumElevationMeters = 14.0;
    surgeSnapshot->peakWaveHeightMeters = 2.0;
    waterClipmapRelief.localFlow = surgeSnapshot;
    const SurfaceClipmapUpdateResult surgeResult =
        updateSurfaceClipmapRings(rings, tracking, explorer, radiusMeters, &waterClipmapRelief, nullptr);

    // 5. Verify shallow-water wave exposure BFS cache preserves exact parity across steady and changed wet topologies.
    engine::surfaceFlowPatch::PatchOceanWaveForcingState forcing{};
    forcing.valid = true;
    forcing.dominantWaveDirectionUnit = explorer.east;
    LocalSurfaceFlowSnapshot exposureSnapshot = *waterSnapshot;
    exposureSnapshot.mobileDepthMeters[3U * 8U + 3U] = 0.0f;
    engine::surfaceFlowPatch::computeSnapshotWaveExposureAndFoam(forcing, exposureSnapshot);
    const std::vector<float> firstExposure = exposureSnapshot.waveExposureFraction;
    exposureSnapshot.waveExposureFraction.clear();
    engine::surfaceFlowPatch::computeSnapshotWaveExposureAndFoam(forcing, exposureSnapshot);
    const bool exposureCacheBitExact = (exposureSnapshot.waveExposureFraction == firstExposure);
    exposureSnapshot.mobileDepthMeters[3U * 8U + 4U] = 0.0f;
    engine::surfaceFlowPatch::computeSnapshotWaveExposureAndFoam(forcing, exposureSnapshot);
    const bool exposureUpdatedOnTopologyChange = (exposureSnapshot.waveExposureFraction != firstExposure);

    // 6. Verify dynamic magma heightfield outer blend margin parity at blendWeight = 0.01 against uncached
    //    SampleDynamicFlowCell / EvaluateDynamicHeightfieldChunk for (a) cold shore rock next to 1950 K flow and
    //    (b) solidified patch edge over 1950 K molten ocean.
    const auto verifyDynamicMagmaOuterBlendCase =
        [&](float outerTemperatureKelvin, float outerMobileDepthMeters, float outerLiquidFraction,
            bool outerHasNearbyMoltenFluid, glm::vec3 outerAlbedoRgb, double patchElevationMeters,
            float patchMobileDepthMeters, float patchTemperatureKelvin, float patchLiquidFraction,
            glm::vec3 patchAlbedoRgb, float& cachedTemperatureOut) -> bool {
        LocalSurfaceFlowSnapshot magmaFlow{};
        magmaFlow.fluidKind = SurfaceFlowFluidKind::Magma;
        magmaFlow.planetRadiusMeters = radiusMeters;
        magmaFlow.worldCrustSeed = crustSeed;
        magmaFlow.ambientSkinSolidusKelvin = 1350.0;
        magmaFlow.ambientSkinLiquidusKelvin = 1850.0;
        magmaFlow.ambientSkinPercolationThreshold = 0.40;
        magmaFlow.sessionElapsedSeconds = 37.5;
        magmaFlow.gridSideCells = 2U;
        magmaFlow.cellSpacingMeters = 2.0;
        magmaFlow.halfExtentMeters = 2.0;
        magmaFlow.hasActiveMobileFlow = true;
        magmaFlow.surfaceElevationMeters.assign(4U, patchElevationMeters);
        magmaFlow.mobileDepthMeters.assign(4U, patchMobileDepthMeters);
        magmaFlow.temperatureKelvin.assign(4U, patchTemperatureKelvin);
        magmaFlow.bulkTemperatureKelvin.assign(4U, patchTemperatureKelvin);
        magmaFlow.liquidMassFraction.assign(4U, patchLiquidFraction);
        magmaFlow.matteAlbedoRgb.assign(4U, patchAlbedoRgb);

        const DynamicFlowCellTemplate vertexTemplate{
            .southWestIndex = 0U,
            .weightEast = 0.5f,
            .weightSouth = 0.5f,
            .blendWeight = 0.01f,
            .baseElevationMeters = 100.0,
            .baseTemperatureKelvin = outerTemperatureKelvin,
            .baseMoltenBulkTemperatureKelvin = outerTemperatureKelvin,
            .baseMatteAlbedoRgb = outerAlbedoRgb,
            .surfaceDirectionUnit = sampleDirection,
        };
        const CachedDynamicMagmaHeightfieldVertex magmaVertex{
            .voronoiHits = precomputeMagmaCrustVoronoiHits(sampleDirection, radiusMeters, crustSeed, 0.25),
            .mobileFluidDepthMeters = outerMobileDepthMeters,
            .liquidMassFraction = outerLiquidFraction,
            .solidusTemperatureKelvin = 1350.0f,
            .liquidusTemperatureKelvin = 1850.0f,
            .meltPercolationThreshold = 0.40f,
            .hasNearbyMoltenFluid = outerHasNearbyMoltenFluid,
        };

        CachedDynamicChunkBase cachedBase{};
        cachedBase.chunk = {0.0f, 0.0f, 4.0f, 0.0f};
        cachedBase.hasAnyBlendedCell = true;
        cachedBase.continuousHeightfieldTemplates.assign(continuousHeightfieldPaddedElevationCount, vertexTemplate);
        cachedBase.continuousHeightfieldMagmaVertices.assign(continuousHeightfieldPaddedElevationCount, magmaVertex);

        CachedDynamicChunkBase uncachedBase = cachedBase;
        uncachedBase.continuousHeightfieldMagmaVertices.clear();

        CachedSurfaceChunkGeometry cachedBaked{};
        bakeDynamicMagmaHeightfieldFromStaticBase(cachedBaked, cachedBase, magmaFlow, nullptr, radiusMeters);
        CachedSurfaceChunkGeometry uncachedBaked{};
        bakeDynamicContinuousHeightfieldFromBase(uncachedBaked, uncachedBase, magmaFlow, false, nullptr, radiusMeters);

        PackedAlbedoCache directAlbedoCache{};
        double directElevationMeters = vertexTemplate.baseElevationMeters;
        const SampledSurfaceCell directBaseCell{
            .surfaceTemperatureKelvin = outerTemperatureKelvin,
            .matteAlbedoRgb = outerAlbedoRgb,
            .packedMatteAlbedo = directAlbedoCache.pack(outerAlbedoRgb, 0.0f),
        };
        const SampledSurfaceCell directCell = evaluateDynamicFlowCell(magmaFlow, vertexTemplate, directBaseCell,
                                                                      directAlbedoCache, &directElevationMeters);

        constexpr std::size_t probeVertexIndex = 8U * heightfieldVerticesPerSide + 8U;
        constexpr std::size_t temperatureBaseWord = 2U + heightfieldPaddedElevationWords;
        constexpr std::size_t albedoBaseWord = temperatureBaseWord + heightfieldVertexAttributeWords;
        const float cachedElevation = evaluateBakedHeightfieldElevationMeters(cachedBaked.heightfieldRoofWords, {8, 8});
        const float uncachedElevation =
            evaluateBakedHeightfieldElevationMeters(uncachedBaked.heightfieldRoofWords, {8, 8});
        const float cachedPackedTemperature =
            loadBakedHeightfieldScalar(cachedBaked.heightfieldRoofWords, temperatureBaseWord, probeVertexIndex);
        const float uncachedPackedTemperature =
            loadBakedHeightfieldScalar(uncachedBaked.heightfieldRoofWords, temperatureBaseWord, probeVertexIndex);
        const float cachedTemperature = unpackSurfaceTemperatureKelvinFromSafeFloat(cachedPackedTemperature);
        const float uncachedTemperature = unpackSurfaceTemperatureKelvinFromSafeFloat(uncachedPackedTemperature);
        const float cachedPackedAlbedo =
            loadBakedHeightfieldScalar(cachedBaked.heightfieldRoofWords, albedoBaseWord, probeVertexIndex);
        const float uncachedPackedAlbedo =
            loadBakedHeightfieldScalar(uncachedBaked.heightfieldRoofWords, albedoBaseWord, probeVertexIndex);
        cachedTemperatureOut = cachedTemperature;
        return std::abs(cachedElevation - uncachedElevation) <= 1.0e-5f &&
               std::abs(cachedElevation - static_cast<float>(directElevationMeters)) <= 1.0e-5f &&
               cachedPackedTemperature == uncachedPackedTemperature &&
               std::abs(cachedTemperature - uncachedTemperature) <= 1.0e-3f &&
               std::abs(cachedTemperature - directCell.surfaceTemperatureKelvin) <= 0.125f + 1.0e-4f &&
               cachedPackedAlbedo == uncachedPackedAlbedo && cachedPackedAlbedo == directCell.packedMatteAlbedo;
    };

    float coldShoreMarginTemperature = 0.0f;
    const bool coldShoreOuterBlendPassed =
        verifyDynamicMagmaOuterBlendCase(600.0f, 0.0f, 0.0f, false, {0.35f, 0.33f, 0.31f}, 104.0, 6.0f, 1950.0f, 0.92f,
                                         {0.06f, 0.05f, 0.045f}, coldShoreMarginTemperature) &&
        coldShoreMarginTemperature < 625.0f;
    float solidifiedEdgeMarginTemperature = 0.0f;
    const bool solidifiedEdgeOuterBlendPassed =
        verifyDynamicMagmaOuterBlendCase(1950.0f, 1.0f, 1.0f, true, baseAlbedo, 100.0, 0.01f, 900.0f, 0.0f,
                                         {0.08f, 0.075f, 0.07f}, solidifiedEdgeMarginTemperature) &&
        solidifiedEdgeMarginTemperature < 1900.0f;

    // 7. Verify coastal shoreline chunks cache Pass-1 solid geometry once while patching live runup Lekner-Dorf
    //    wetting, deep-ocean seam skirts never freeze frame-0 wave spikes, pure-water 8 m chunks route to discard-free
    //    Early-Z interiorPipeline, and progressive quadtree fallback guarantees zero holes and zero overlap.
    const std::size_t planetaryCellCount = grid->totalCellCount;
    const glm::vec3 dryShoreAlbedo{0.48f, 0.46f, 0.44f};
    std::vector<double> coastalElevations(planetaryCellCount, 12.2);
    std::vector<double> coastalTemperatures(planetaryCellCount, 288.0);
    std::vector<glm::vec3> coastalAlbedos(planetaryCellCount, dryShoreAlbedo);
    PlanetarySurfaceRelief coastalPlanetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, coastalElevations, coastalTemperatures, coastalAlbedos, true);
    coastalPlanetary.isUniformElevation = false;
    coastalPlanetary.hydrosphere.cellWaterDepthMeters.assign(planetaryCellCount, 0.0f);
    coastalPlanetary.hydrosphere.cellWaterSurfaceElevationMeters.assign(planetaryCellCount, 12.0);
    coastalPlanetary.hydrosphere.cellSurfaceIceFraction.assign(planetaryCellCount, 0.0f);
    coastalPlanetary.hydrosphere.cellSeaIceThicknessMeters.assign(planetaryCellCount, 0.0f);
    std::size_t dryShoreCellIndex = 0U;
    double bestDryShoreCoordinateX = 2.0;
    for (std::size_t cellIndex = 0U; cellIndex < planetaryCellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        if (direction.coordinateX < 0.0) {
            coastalPlanetary.cellElevationsMeters[cellIndex] = 10.0;
            coastalPlanetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(10.0);
            coastalPlanetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 2.0f;
        } else if (direction.coordinateZ > 0.5 && direction.coordinateX < bestDryShoreCoordinateX) {
            bestDryShoreCoordinateX = direction.coordinateX;
            dryShoreCellIndex = cellIndex;
        }
    }
    refreshPlanetarySurfaceReliefBounds(coastalPlanetary);
    const auto& dryShoreDirectionCore = grid->cellDirections[dryShoreCellIndex];
    const SurfaceExplorer coastalExplorer = placeSurfaceExplorer(glm::normalize(glm::dvec3{
        dryShoreDirectionCore.coordinateX, dryShoreDirectionCore.coordinateY, dryShoreDirectionCore.coordinateZ}));

    auto calmCoastalFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    calmCoastalFlow->fluidKind = SurfaceFlowFluidKind::Water;
    calmCoastalFlow->planetRadiusMeters = radiusMeters;
    calmCoastalFlow->gridSideCells = 16U;
    calmCoastalFlow->cellSpacingMeters = 4.0;
    calmCoastalFlow->halfExtentMeters = 32.0;
    calmCoastalFlow->edgeBlendMarginMeters = 8.0;
    calmCoastalFlow->centerDirectionUnit = coastalExplorer.up;
    calmCoastalFlow->eastAxisUnit = coastalExplorer.east;
    calmCoastalFlow->southAxisUnit = coastalExplorer.south;
    calmCoastalFlow->minimumNormalDot = 0.99;
    calmCoastalFlow->hasActiveMobileFlow = true;
    calmCoastalFlow->patchRevision = 1U;
    const std::size_t coastalFlowCellCount =
        static_cast<std::size_t>(calmCoastalFlow->gridSideCells) * calmCoastalFlow->gridSideCells;
    calmCoastalFlow->surfaceElevationMeters.assign(coastalFlowCellCount, 12.2);
    calmCoastalFlow->mobileDepthMeters.assign(coastalFlowCellCount, 0.0f);
    calmCoastalFlow->temperatureKelvin.assign(coastalFlowCellCount, 288.0f);
    calmCoastalFlow->matteAlbedoRgb.assign(coastalFlowCellCount, dryShoreAlbedo);
    calmCoastalFlow->initialWaterMask.assign(coastalFlowCellCount, 0U);
    calmCoastalFlow->minimumElevationMeters = 12.0;
    calmCoastalFlow->maximumElevationMeters = 12.2;

    const SurfaceRelief coastalRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(coastalPlanetary),
        .localFlow = calmCoastalFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const glm::vec4 coastalFourMeterChunk{0.0f, 0.0f, 4.0f, 0.0f};
    const glm::vec4 coastalEightMeterChunk{0.0f, 0.0f, 8.0f, 0.0f};
    CachedDynamicChunkBase coastalFourMeterBase{};
    buildDynamicChunkBase(coastalFourMeterBase, coastalFourMeterChunk, coastalRelief,
                          coastalRelief.planetaryCells.get(), *calmCoastalFlow, coastalExplorer, radiusMeters);
    CachedDynamicChunkBase coastalEightMeterBase{};
    buildDynamicContinuousHeightfieldBase(coastalEightMeterBase, coastalEightMeterChunk, coastalRelief,
                                          coastalRelief.planetaryCells.get(), *calmCoastalFlow, coastalExplorer,
                                          radiusMeters);

    auto runupCoastalFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*calmCoastalFlow);
    runupCoastalFlow->patchRevision = 2U;
    runupCoastalFlow->surfaceElevationMeters.assign(coastalFlowCellCount, 12.8);
    runupCoastalFlow->mobileDepthMeters.assign(coastalFlowCellCount, 0.6f);
    runupCoastalFlow->maximumElevationMeters = 12.8;
    runupCoastalFlow->peakWaveHeightMeters = 0.6;
    SurfaceRelief runupCoastalRelief = coastalRelief;
    runupCoastalRelief.localFlow = runupCoastalFlow;

    CachedSurfaceChunkGeometry runupFourMeterBaked{};
    bakeDynamicFlowChunkFromBase(runupFourMeterBaked, coastalFourMeterBase, runupCoastalRelief,
                                 runupCoastalRelief.planetaryCells.get(), *runupCoastalFlow, coastalExplorer,
                                 radiusMeters, true);
    CachedSurfaceChunkGeometry runupEightMeterBaked{};
    bakeDynamicContinuousHeightfieldFromBase(runupEightMeterBaked, coastalEightMeterBase, *runupCoastalFlow, true,
                                             runupCoastalRelief.planetaryCells.get(), radiusMeters);
    const float fourMeterFloodedPackedAlbedo = loadBakedHeightfieldScalar(
        runupFourMeterBaked.heightfieldRoofWords,
        2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords, 8U * heightfieldVerticesPerSide + 8U);
    const glm::vec3 fourMeterFloodedAlbedo = unpackSurfaceMatteAlbedoFromSafeFloat(fourMeterFloodedPackedAlbedo);
    const float eightMeterFloodedPackedAlbedo = loadBakedHeightfieldScalar(
        runupEightMeterBaked.heightfieldRoofWords,
        2U + heightfieldPaddedElevationWords + heightfieldVertexAttributeWords, 8U * heightfieldVerticesPerSide + 8U);
    const glm::vec3 eightMeterFloodedAlbedo = unpackSurfaceMatteAlbedoFromSafeFloat(eightMeterFloodedPackedAlbedo);
    const float expectedLeknerDorfWetRed =
        (1.0f - 0.02037f) * (1.0f - 0.475f) * dryShoreAlbedo.r / (1.0f - 0.475f * dryShoreAlbedo.r);
    const bool coastalRunupWettedPassed =
        !coastalFourMeterBase.continuousHeightfieldTemplates[9U * heightfieldPaddedVerticesPerSide + 9U]
             .oceanSurfaceDecomposition.hasWater &&
        coastalFourMeterBase.staticWaterHeightfieldOpaquePass &&
        coastalFourMeterBase.staticWaterHeightfieldOpaquePass->valid &&
        coastalFourMeterBase.staticWaterHeightfieldOpaquePass->hasPotentialDynamicShoreWetting &&
        coastalEightMeterBase.staticWaterHeightfieldOpaquePass &&
        coastalEightMeterBase.staticWaterHeightfieldOpaquePass->valid &&
        coastalEightMeterBase.staticWaterHeightfieldOpaquePass->hasPotentialDynamicShoreWetting &&
        runupFourMeterBaked.waterSurfaceWords.size() == waterSurfaceChunkDrawWords &&
        runupEightMeterBaked.waterSurfaceWords.size() == waterSurfaceChunkDrawWords &&
        std::abs(fourMeterFloodedAlbedo.r - expectedLeknerDorfWetRed) < 0.02f &&
        std::abs(eightMeterFloodedAlbedo.r - expectedLeknerDorfWetRed) < 0.02f;

    std::vector<double> deepOceanElevations(planetaryCellCount, -12.15);
    PlanetarySurfaceRelief deepOceanPlanetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, deepOceanElevations, coastalTemperatures, coastalAlbedos, true);
    deepOceanPlanetary.isUniformElevation = false;
    deepOceanPlanetary.hydrosphere.cellWaterDepthMeters.assign(planetaryCellCount, 12.15f);
    deepOceanPlanetary.hydrosphere.cellWaterSurfaceElevationMeters.assign(planetaryCellCount, 0.0);
    deepOceanPlanetary.hydrosphere.cellSurfaceIceFraction.assign(planetaryCellCount, 0.0f);
    deepOceanPlanetary.hydrosphere.cellSeaIceThicknessMeters.assign(planetaryCellCount, 0.0f);
    refreshPlanetarySurfaceReliefBounds(deepOceanPlanetary);

    auto calmDeepFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*calmCoastalFlow);
    calmDeepFlow->centerDirectionUnit = explorer.up;
    calmDeepFlow->eastAxisUnit = explorer.east;
    calmDeepFlow->southAxisUnit = explorer.south;
    calmDeepFlow->surfaceElevationMeters.assign(coastalFlowCellCount, 0.0);
    calmDeepFlow->mobileDepthMeters.assign(coastalFlowCellCount, 12.15f);
    calmDeepFlow->temperatureKelvin.assign(coastalFlowCellCount, 288.0f);
    calmDeepFlow->initialWaterMask.assign(coastalFlowCellCount, 1U);
    calmDeepFlow->minimumElevationMeters = 0.0;
    calmDeepFlow->maximumElevationMeters = 0.0;
    calmDeepFlow->peakWaveHeightMeters = 0.5;

    auto frameZeroSpikeDeepFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*calmDeepFlow);
    frameZeroSpikeDeepFlow->surfaceElevationMeters.assign(coastalFlowCellCount, 6.0);
    frameZeroSpikeDeepFlow->mobileDepthMeters.assign(coastalFlowCellCount, 18.15f);
    frameZeroSpikeDeepFlow->temperatureKelvin.assign(coastalFlowCellCount, 335.0f);
    frameZeroSpikeDeepFlow->maximumElevationMeters = 6.0;
    frameZeroSpikeDeepFlow->peakWaveHeightMeters = 1.5;

    const auto deepOceanPlanetaryShared = std::make_shared<const PlanetarySurfaceRelief>(std::move(deepOceanPlanetary));
    const SurfaceRelief calmDeepRelief{
        .reference = {},
        .planetaryCells = deepOceanPlanetaryShared,
        .localFlow = calmDeepFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const SurfaceRelief spikeDeepRelief{
        .reference = {},
        .planetaryCells = deepOceanPlanetaryShared,
        .localFlow = frameZeroSpikeDeepFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const glm::vec4 deepSeamChunk{0.0f, 0.0f, 4.0f, static_cast<float>(eastCoarseEdge)};
    CachedDynamicChunkBase calmDeepBase{};
    buildDynamicChunkBase(calmDeepBase, deepSeamChunk, calmDeepRelief, calmDeepRelief.planetaryCells.get(),
                          *calmDeepFlow, explorer, radiusMeters);
    CachedDynamicChunkBase spikeDeepBase{};
    buildDynamicChunkBase(spikeDeepBase, deepSeamChunk, spikeDeepRelief, spikeDeepRelief.planetaryCells.get(),
                          *frameZeroSpikeDeepFlow, explorer, radiusMeters);
    const bool staticSeabedWaveInvariantPassed =
        calmDeepBase.staticWaterHeightfieldOpaquePass && calmDeepBase.staticWaterHeightfieldOpaquePass->valid &&
        spikeDeepBase.staticWaterHeightfieldOpaquePass && spikeDeepBase.staticWaterHeightfieldOpaquePass->valid &&
        !calmDeepBase.staticWaterHeightfieldOpaquePass->opaqueGeometry.heightfieldRoofWords.empty() &&
        calmDeepBase.staticWaterHeightfieldOpaquePass->opaqueGeometry.heightfieldRoofWords ==
            spikeDeepBase.staticWaterHeightfieldOpaquePass->opaqueGeometry.heightfieldRoofWords;

    CachedSurfaceChunkGeometry decoupledDeepFourMeterBaked{};
    bakeDynamicFlowChunkFromBase(decoupledDeepFourMeterBaked, calmDeepBase, calmDeepRelief,
                                 calmDeepRelief.planetaryCells.get(), *calmDeepFlow, explorer, radiusMeters, true,
                                 true);
    const bool decoupledFourMeterOpaqueOmissionPassed =
        decoupledDeepFourMeterBaked.omitOpaqueRoofPass && decoupledDeepFourMeterBaked.heightfieldRoofWords.empty() &&
        decoupledDeepFourMeterBaked.waterSurfaceWords.size() == waterSurfaceChunkDrawWords &&
        !decoupledDeepFourMeterBaked.waterSurfaceHasDryShorelineVertex;

    CachedDynamicChunkBase calmDeepHeightfieldBase{};
    buildDynamicChunkBase(calmDeepHeightfieldBase, glm::vec4{0.0f, 0.0f, 8.0f, 0.0f}, calmDeepRelief,
                          calmDeepRelief.planetaryCells.get(), *calmDeepFlow, explorer, radiusMeters);
    CachedSurfaceChunkGeometry pureWaterHeightfieldBaked{};
    bakeDynamicContinuousHeightfieldFromBase(pureWaterHeightfieldBaked, calmDeepHeightfieldBase, *calmDeepFlow, true,
                                             calmDeepRelief.planetaryCells.get(), radiusMeters, true);
    TranslucentWaterChunkGrid mixedShoreWaterGrid{};
    mixedShoreWaterGrid.anyInteriorWater = true;
    for (std::size_t rowIndex = 0U; rowIndex < heightfieldPaddedVerticesPerSide; ++rowIndex) {
        for (std::size_t columnIndex = 0U; columnIndex < heightfieldPaddedVerticesPerSide; ++columnIndex) {
            const bool isWetHalf = columnIndex < (heightfieldPaddedVerticesPerSide / 2U);
            const TranslucentWaterSample sample{
                .solidBedElevationMeters = isWetHalf ? -4.0 : 2.0,
                .liquidWaterElevationMeters = 0.0,
                .waterDepthMeters = isWetHalf ? 4.0 : 0.0,
                .waterTemperatureKelvin = 288.0f,
                .hasWater = isWetHalf,
                .hasNearbyWaterSurface = true,
            };
            recordTranslucentWaterGridSample(mixedShoreWaterGrid, rowIndex, columnIndex, sample);
        }
    }
    std::vector<glm::vec4> mixedShoreWaterWords;
    bool mixedShoreHasDryVertex = false;
    bakeWaterSurfaceChunkWords(mixedShoreWaterWords, glm::vec4{0.0f, 0.0f, 8.0f, 0.0f}, mixedShoreWaterGrid,
                               &mixedShoreHasDryVertex);
    const bool pureWaterEarlyZPassed = pureWaterHeightfieldBaked.omitOpaqueRoofPass &&
                                       pureWaterHeightfieldBaked.heightfieldRoofWords.empty() &&
                                       !pureWaterHeightfieldBaked.waterSurfaceWords.empty() &&
                                       !pureWaterHeightfieldBaked.waterSurfaceHasDryShorelineVertex &&
                                       !mixedShoreWaterWords.empty() && mixedShoreHasDryVertex;

    SurfaceChunkGeometryMap progressiveTestEntries{};
    const glm::vec4 parentFallbackChunk{0.0f, 0.0f, 128.0f, 0.0f};
    const std::array<glm::vec4, 4U> childFallbackChunks{
        glm::vec4{0.0f, 0.0f, 64.0f, 0.0f},
        glm::vec4{64.0f, 0.0f, 64.0f, 0.0f},
        glm::vec4{0.0f, 64.0f, 64.0f, 0.0f},
        glm::vec4{64.0f, 64.0f, 64.0f, 0.0f},
    };
    progressiveTestEntries[makeSurfaceChunkCacheKey(parentFallbackChunk)] = CachedSurfaceChunkGeometry{};
    for (std::size_t childIndex = 0U; childIndex < 3U; ++childIndex) {
        progressiveTestEntries[makeSurfaceChunkCacheKey(childFallbackChunks[childIndex])] =
            CachedSurfaceChunkGeometry{};
    }
    std::vector<SurfaceChunkCacheKey> emittedFallbackKeys;
    std::vector<SurfaceChunkCacheKey> fallbackAncestors;
    resolveStaticChunksWithProgressiveFallback(
        childFallbackChunks, progressiveTestEntries,
        [&](const SurfaceChunkCacheKey& emittedKey, CachedSurfaceChunkGeometry&, glm::vec4) {
            emittedFallbackKeys.push_back(emittedKey);
        },
        &fallbackAncestors);
    const bool progressiveQuadtreeFallbackPassed =
        emittedFallbackKeys.size() == 1U &&
        emittedFallbackKeys.front() == makeSurfaceChunkCacheKey(parentFallbackChunk) &&
        fallbackAncestors.size() == 1U && fallbackAncestors.front() == makeSurfaceChunkCacheKey(parentFallbackChunk);

    const bool passed = cacheableContinuousWater && bakedWordCount == heightfieldSurfaceChunkDrawWords &&
                        heightfieldSurfaceChunkDrawWords == 239U && firstRemeshed == 1U && shiftedEdgeRemeshed == 0U &&
                        updatedHeaderEdgeFlags == 5.0f && maximumMagmaElevationDifference < 1.0e-12 &&
                        maximumMagmaTemperatureDifference == 0.0f && maximumMagmaAlbedoDifference == 0.0f &&
                        farCollarParity && coldShoreOuterBlendPassed && solidifiedEdgeOuterBlendPassed &&
                        coastalRunupWettedPassed && staticSeabedWaveInvariantPassed &&
                        decoupledFourMeterOpaqueOmissionPassed && pureWaterEarlyZPassed &&
                        progressiveQuadtreeFallbackPassed && mildWaveResult.updatedTexelCount == 0U &&
                        anchorShiftResult.updatedTexelCount == 0U && surgeResult.updatedTexelCount > 0U &&
                        exposureCacheBitExact && exposureUpdatedOnTopologyChange;
    std::printf("  [wave1c-contracts] cacheableWater=%d compactWords=%zu edgeHitRemesh=%zu magmaErr=(%.1e m,%.1e K) "
                "farCollar=%d magmaOuterBlend=%d/%d(%.1fK,%.1fK) coastalRunup=%d seabedWaveInvariant=%d "
                "decoupled4mWater=%d earlyZWater=%d progressiveCut=%d waterClipmapSkip=%zu/%zu->%zu bfsCache=%d/%d\n",
                cacheableContinuousWater ? 1 : 0, bakedWordCount, shiftedEdgeRemeshed, maximumMagmaElevationDifference,
                maximumMagmaTemperatureDifference, farCollarParity ? 1 : 0, coldShoreOuterBlendPassed ? 1 : 0,
                solidifiedEdgeOuterBlendPassed ? 1 : 0, coldShoreMarginTemperature, solidifiedEdgeMarginTemperature,
                coastalRunupWettedPassed ? 1 : 0, staticSeabedWaveInvariantPassed ? 1 : 0,
                decoupledFourMeterOpaqueOmissionPassed ? 1 : 0, pureWaterEarlyZPassed ? 1 : 0,
                progressiveQuadtreeFallbackPassed ? 1 : 0, mildWaveResult.updatedTexelCount,
                anchorShiftResult.updatedTexelCount, surgeResult.updatedTexelCount, exposureCacheBitExact ? 1 : 0,
                exposureUpdatedOnTopologyChange ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyZeroWordSurfaceAttributePackingContract() {
    // 1. Exact GPU record word budgets must match the documented schemas (202 words for Pass 2 water with 37 words
    //    of signed-sqrt dual-vertex chart velocity packing).
    const bool wordBudgetsUnchanged = heightfieldSurfaceChunkDrawWords == 239U && waterSurfaceChunkDrawWords == 202U &&
                                      surfaceChunkDrawWords == 2U && surfaceGapDrawWords == 3U;

    // 2. Piecewise-linear temperature round-trip: exact 0 K, <= 0.125 K across [0 .. 4,095.75 K], and <= 0.5 K across
    //    [4,096 .. 20,479 K], with safe-float bit 29 == 1 and bits 30..31 == 0 everywhere.
    bool temperaturePrecisionValid =
        unpackSurfaceTemperatureKelvinFromSafeFloat(packSurfaceTemperatureAndAttributesToSafeFloat(0.0f)) == 0.0f;
    float maximumLowRangeErrorKelvin = 0.0f;
    for (int step = 0; step <= 40957; step += 7) {
        const float temperatureKelvin = static_cast<float>(step) * 0.1f;
        const float packed = packSurfaceTemperatureAndAttributesToSafeFloat(temperatureKelvin);
        const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
        const float unpacked = unpackSurfaceTemperatureKelvinFromSafeFloat(packed);
        const float errorKelvin = std::abs(unpacked - temperatureKelvin);
        maximumLowRangeErrorKelvin = std::max(maximumLowRangeErrorKelvin, errorKelvin);
        if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) ||
            (bits & 0xE0000000U) != 0x20000000U || errorKelvin > 0.125f + 1.0e-5f) {
            temperaturePrecisionValid = false;
            break;
        }
    }
    float maximumHighRangeErrorKelvin = 0.0f;
    for (float temperatureKelvin = 4096.0f; temperatureKelvin <= 20479.0f && temperaturePrecisionValid;
         temperatureKelvin += 13.37f) {
        const float packed = packSurfaceTemperatureAndAttributesToSafeFloat(temperatureKelvin);
        const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
        const float unpacked = unpackSurfaceTemperatureKelvinFromSafeFloat(packed);
        const float errorKelvin = std::abs(unpacked - temperatureKelvin);
        maximumHighRangeErrorKelvin = std::max(maximumHighRangeErrorKelvin, errorKelvin);
        if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) ||
            (bits & 0xE0000000U) != 0x20000000U || errorKelvin > 0.5f + 1.0e-4f) {
            temperaturePrecisionValid = false;
            break;
        }
    }
    const float maximumBoundaryUnpacked =
        unpackSurfaceTemperatureKelvinFromSafeFloat(packSurfaceTemperatureAndAttributesToSafeFloat(20479.0f));
    temperaturePrecisionValid = temperaturePrecisionValid && std::abs(maximumBoundaryUnpacked - 20479.0f) < 1.0e-3f;

    // 3. Exhaustive bit-safety & exact quantized round-trip across all 14 bits of Word A optical channels.
    bool opticalBitPackingValid = true;
    constexpr std::array<float, 3U> probeTemperatures{0.0f, 288.25f, 4095.75f};
    for (const float probeTemperature : probeTemperatures) {
        for (std::uint32_t grainCode = 0U; grainCode < 4U && opticalBitPackingValid; ++grainCode) {
            for (std::uint32_t strataCode = 0U; strataCode < 16U && opticalBitPackingValid; strataCode += 3U) {
                for (std::uint32_t wetnessCode = 0U; wetnessCode < 16U && opticalBitPackingValid; wetnessCode += 3U) {
                    for (std::uint32_t roughnessCode = 0U; roughnessCode < 16U && opticalBitPackingValid;
                         roughnessCode += 3U) {
                        const SurfaceOpticalProperties inputOpticalProperties{
                            .roughness = 0.08f + static_cast<float>(roughnessCode) * (0.90f / 15.0f),
                            .wetness = static_cast<float>(wetnessCode) / 15.0f,
                            .exposedBedrockStrata = static_cast<float>(strataCode) / 15.0f,
                            .snowIceCover = 0.0f,
                            .mineralGrainScale = static_cast<float>(grainCode) / 3.0f,
                        };
                        const float packed =
                            packSurfaceTemperatureAndAttributesToSafeFloat(probeTemperature, inputOpticalProperties);
                        const std::uint32_t bits = std::bit_cast<std::uint32_t>(packed);
                        const std::uint32_t exponentBits = (bits >> 23U) & 255U;
                        const auto unpacked = unpackSurfaceOpticalAttributesFromTemperatureWord(packed);
                        const float expectedWetness =
                            probeTemperature > 1100.0f ? 0.0f : inputOpticalProperties.wetness;
                        if (!std::isfinite(packed) || !std::isnormal(packed) || !(packed > 0.0f) ||
                            (bits & 0xE0000000U) != 0x20000000U || exponentBits < 64U || exponentBits > 127U ||
                            std::abs(unpacked.roughness - inputOpticalProperties.roughness) > 1.0e-5f ||
                            std::abs(unpacked.wetness - expectedWetness) > 1.0e-5f ||
                            std::abs(unpacked.exposedBedrockStrata - inputOpticalProperties.exposedBedrockStrata) >
                                1.0e-5f ||
                            std::abs(unpacked.mineralGrainScale - inputOpticalProperties.mineralGrainScale) > 1.0e-5f) {
                            opticalBitPackingValid = false;
                            break;
                        }
                    }
                }
            }
        }
    }

    // 4. Verify heightfield LOD transition blending unpacks -> interpolates -> repacks Word A & Word B cleanly.
    const SurfaceOpticalProperties dryOpticalProperties{.roughness = 0.86f,
                                                        .wetness = 0.0f,
                                                        .exposedBedrockStrata = 0.0f,
                                                        .snowIceCover = 0.0f,
                                                        .mineralGrainScale = 0.0f};
    const SurfaceOpticalProperties wetSnowOpticalProperties{.roughness = 0.20f,
                                                            .wetness = 1.0f,
                                                            .exposedBedrockStrata = 1.0f,
                                                            .snowIceCover = 1.0f,
                                                            .mineralGrainScale = 1.0f};
    std::vector<glm::vec4> sourceWords(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    std::vector<glm::vec4> targetWords(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
    constexpr std::size_t temperatureBaseWord = 2U + heightfieldPaddedElevationWords;
    constexpr std::size_t albedoBaseWord = temperatureBaseWord + heightfieldVertexAttributeWords;
    sourceWords[temperatureBaseWord] =
        glm::vec4{packSurfaceTemperatureAndAttributesToSafeFloat(260.0f, dryOpticalProperties)};
    targetWords[temperatureBaseWord] =
        glm::vec4{packSurfaceTemperatureAndAttributesToSafeFloat(340.0f, wetSnowOpticalProperties)};
    sourceWords[albedoBaseWord] = glm::vec4{packSurfaceMatteAlbedoToSafeFloat({0.10f, 0.10f, 0.10f}, 0.0f, 0.0f)};
    targetWords[albedoBaseWord] = glm::vec4{packSurfaceMatteAlbedoToSafeFloat({0.70f, 0.70f, 0.70f}, 0.0f, 1.0f)};
    std::vector<glm::vec4> blendedWords;
    blendHeightfieldRoofWords(sourceWords, targetWords, 0.5f, blendedWords);
    const float midpointTemperature = unpackSurfaceTemperatureKelvinFromSafeFloat(blendedWords[temperatureBaseWord].x);
    const float midpointSnowIce = unpackSurfaceSnowIceCoverFromSafeFloat(blendedWords[albedoBaseWord].x);
    const auto midpointOpticalProperties =
        unpackSurfaceOpticalAttributesFromTemperatureWord(blendedWords[temperatureBaseWord].x, midpointSnowIce);
    const bool transitionBlendValid = std::abs(midpointTemperature - 300.0f) <= 0.25f &&
                                      std::abs(midpointOpticalProperties.roughness - 0.53f) <= 0.04f &&
                                      std::abs(midpointOpticalProperties.wetness - 0.50f) <= 0.07f &&
                                      std::abs(midpointOpticalProperties.exposedBedrockStrata - 0.50f) <= 0.07f &&
                                      std::abs(midpointOpticalProperties.snowIceCover - 0.50f) <= 0.10f;

    const bool passed =
        wordBudgetsUnchanged && temperaturePrecisionValid && opticalBitPackingValid && transitionBlendValid;
    std::printf("  [zero-word-pack] words=%d tempErr=(low=%.4fK high=%.4fK) opticalBits=%d transitionBlend=%d\n",
                wordBudgetsUnchanged ? 1 : 0, maximumLowRangeErrorKelvin, maximumHighRangeErrorKelvin,
                opticalBitPackingValid ? 1 : 0, transitionBlendValid ? 1 : 0);
    return passed;
}

// Verifies Fix 3 [T2 P2-1]: molten (1500 K) and quenched basalt crust (750 K) magma overlays over a snowy wet base cell
// (snowIceCover=1.0, wetness=0.35) clear snow/wetness across Word A and Word B, and evaluateFastDynamicMagmaCell stays
// bit-for-bit identical in both Word A and Word B to evaluateDynamicFlowCell across outer, dry, and blended cells.
[[nodiscard]] bool verifyVolcanicAndDynamicMagmaOpticalContracts() {
    constexpr double radiusMeters = 6'371'000.0;
    const glm::dvec3 siteDirection = glm::normalize(glm::dvec3{0.25, 0.92, 0.30});
    const SurfaceExplorer frame = placeSurfaceExplorer(siteDirection);

    LocalSurfaceFlowSnapshot magmaFlow{};
    magmaFlow.fluidKind = SurfaceFlowFluidKind::Magma;
    magmaFlow.centerDirectionUnit = frame.up;
    magmaFlow.eastAxisUnit = frame.east;
    magmaFlow.southAxisUnit = frame.south;
    magmaFlow.planetRadiusMeters = radiusMeters;
    magmaFlow.gridSideCells = 2U;
    magmaFlow.cellSpacingMeters = 2.0;
    magmaFlow.halfExtentMeters = 2.0;
    magmaFlow.hasActiveMobileFlow = true;
    magmaFlow.useUniformAmbientShaderCooling = false;
    magmaFlow.ambientSkinSolidusKelvin = 1280.0;
    magmaFlow.ambientSkinLiquidusKelvin = 1480.0;
    magmaFlow.ambientSkinPercolationThreshold = 0.40;
    magmaFlow.sessionElapsedSeconds = 12.0;
    magmaFlow.worldCrustSeed = 4242U;
    magmaFlow.surfaceElevationMeters = {100.0, 100.0, 100.0, 100.0};
    magmaFlow.mobileDepthMeters = {1.5f, 1.5f, 1.5f, 1.5f};
    magmaFlow.temperatureKelvin = {1500.0f, 1500.0f, 1500.0f, 1500.0f};
    magmaFlow.bulkTemperatureKelvin = {1500.0f, 1500.0f, 1500.0f, 1500.0f};
    magmaFlow.liquidMassFraction = {0.85f, 0.85f, 0.85f, 0.85f};
    magmaFlow.matteAlbedoRgb = {
        {0.05f, 0.048f, 0.045f}, {0.05f, 0.048f, 0.045f}, {0.05f, 0.048f, 0.045f}, {0.05f, 0.048f, 0.045f}};

    const SurfaceOpticalProperties snowyBaseOptical{
        .roughness = 0.52f,
        .wetness = 0.35f,
        .exposedBedrockStrata = 0.60f,
        .snowIceCover = 1.0f,
        .mineralGrainScale = 0.05f,
    };
    const glm::vec3 snowyBaseAlbedo{0.82f, 0.85f, 0.90f};
    const SampledSurfaceCell snowyBaseCell{
        .column = makeSurfaceVoxelColumn(100.0),
        .surfaceTemperatureKelvin = 250.0f,
        .matteAlbedoRgb = snowyBaseAlbedo,
        .packedMatteAlbedo = 0.0f,
        .opticalProperties = snowyBaseOptical,
    };

    const CachedMagmaCrustVoronoiHits cachedHits =
        precomputeMagmaCrustVoronoiHits(siteDirection, radiusMeters, magmaFlow.worldCrustSeed, 0.25);

    const auto compareFastAndGeneral =
        [&](const LocalSurfaceFlowSnapshot& flow, const DynamicFlowCellTemplate& cellTemplate,
            const SampledSurfaceCell& baseCell, SampledSurfaceCell& generalOut) noexcept -> bool {
        PackedAlbedoCache generalCache{};
        generalOut = evaluateDynamicFlowCell(flow, cellTemplate, baseCell, generalCache);
        const CachedDynamicMagmaHeightfieldVertex magmaVertex{
            .voronoiHits = cachedHits,
            .mobileFluidDepthMeters = 1.0f,
            .liquidMassFraction = 1.0f,
            .solidusTemperatureKelvin = 0.0f,
            .liquidusTemperatureKelvin = 0.0f,
            .meltPercolationThreshold = 0.0f,
            .hasNearbyMoltenFluid = false,
        };
        CachedDynamicChunkBase fastBase{};
        fastBase.chunk = {0.0f, 0.0f, 4.0f, 0.0f};
        fastBase.hasAnyBlendedCell = true;
        fastBase.continuousHeightfieldTemplates.assign(continuousHeightfieldPaddedElevationCount, cellTemplate);
        fastBase.continuousHeightfieldMagmaVertices.assign(continuousHeightfieldPaddedElevationCount, magmaVertex);
        CachedSurfaceChunkGeometry fastBaked{};
        bakeDynamicMagmaHeightfieldFromStaticBase(fastBaked, fastBase, flow, nullptr, radiusMeters);
        constexpr std::size_t probeVertexIndex = 8U * heightfieldVerticesPerSide + 8U;
        constexpr std::size_t temperatureBaseWord = 2U + heightfieldPaddedElevationWords;
        constexpr std::size_t albedoBaseWord = temperatureBaseWord + heightfieldVertexAttributeWords;
        const std::uint32_t generalWordA = std::bit_cast<std::uint32_t>(packSampledCellTemperatureWord(generalOut));
        const std::uint32_t fastWordA = std::bit_cast<std::uint32_t>(
            loadBakedHeightfieldScalar(fastBaked.heightfieldRoofWords, temperatureBaseWord, probeVertexIndex));
        const std::uint32_t generalWordB = std::bit_cast<std::uint32_t>(generalOut.packedMatteAlbedo);
        const std::uint32_t fastWordB = std::bit_cast<std::uint32_t>(
            loadBakedHeightfieldScalar(fastBaked.heightfieldRoofWords, albedoBaseWord, probeVertexIndex));
        return generalWordA == fastWordA && generalWordB == fastWordB;
    };

    // 1. Hot 1500 K magma flow interior over snowy base cell.
    const DynamicFlowCellTemplate hotInteriorTemplate{
        .southWestIndex = 0U,
        .weightEast = 0.5f,
        .weightSouth = 0.5f,
        .blendWeight = 1.0f,
        .baseElevationMeters = 100.0,
        .baseTemperatureKelvin = 250.0f,
        .baseMoltenBulkTemperatureKelvin = 250.0f,
        .baseMatteAlbedoRgb = snowyBaseAlbedo,
        .surfaceDirectionUnit = siteDirection,
        .baseOpticalProperties = snowyBaseOptical,
    };
    SampledSurfaceCell hotGeneral{};
    const bool hotParity = compareFastAndGeneral(magmaFlow, hotInteriorTemplate, snowyBaseCell, hotGeneral);
    const bool hotCleared = unpackSurfaceSnowIceCoverFromSafeFloat(hotGeneral.packedMatteAlbedo) == 0.0f &&
                            hotGeneral.opticalProperties.snowIceCover == 0.0f &&
                            hotGeneral.opticalProperties.wetness == 0.0f;

    // 2. Quenched 750 K basalt crust magma flow (both interior blend=1 and partial edge blend=0.5) over snowy base
    // cell.
    LocalSurfaceFlowSnapshot quenchedFlow = magmaFlow;
    quenchedFlow.temperatureKelvin = {750.0f, 750.0f, 750.0f, 750.0f};
    quenchedFlow.bulkTemperatureKelvin = {750.0f, 750.0f, 750.0f, 750.0f};
    quenchedFlow.liquidMassFraction = {0.0f, 0.0f, 0.0f, 0.0f};
    SampledSurfaceCell quenchedGeneral{};
    const bool quenchedParity =
        compareFastAndGeneral(quenchedFlow, hotInteriorTemplate, snowyBaseCell, quenchedGeneral);
    const bool quenchedCleared = unpackSurfaceSnowIceCoverFromSafeFloat(quenchedGeneral.packedMatteAlbedo) == 0.0f &&
                                 quenchedGeneral.opticalProperties.snowIceCover == 0.0f &&
                                 quenchedGeneral.opticalProperties.wetness == 0.0f &&
                                 std::abs(quenchedGeneral.opticalProperties.roughness - 0.78f) < 1.0e-5f;

    DynamicFlowCellTemplate partialEdgeTemplate = hotInteriorTemplate;
    partialEdgeTemplate.blendWeight = 0.5f;
    SampledSurfaceCell edgeGeneral{};
    const bool edgeParity = compareFastAndGeneral(quenchedFlow, partialEdgeTemplate, snowyBaseCell, edgeGeneral);
    const bool edgeCleared = unpackSurfaceSnowIceCoverFromSafeFloat(edgeGeneral.packedMatteAlbedo) == 0.0f &&
                             edgeGeneral.opticalProperties.wetness == 0.0f;

    // 3. Outer magma crust cell (southWestIndex == invalid) over snowy base cell.
    DynamicFlowCellTemplate outerTemplate = hotInteriorTemplate;
    outerTemplate.southWestIndex = invalidLocalFlowCellIndex;
    outerTemplate.baseMoltenBulkTemperatureKelvin = 1480.0f;
    SampledSurfaceCell outerGeneral{};
    const bool outerParity = compareFastAndGeneral(magmaFlow, outerTemplate, snowyBaseCell, outerGeneral);
    const bool outerCleared = unpackSurfaceSnowIceCoverFromSafeFloat(outerGeneral.packedMatteAlbedo) == 0.0f &&
                              outerGeneral.opticalProperties.wetness == 0.0f;

    // 4. Dry fallback cell (!(effectiveBlend > 0.0)) preserves base snowIceCover bit-for-bit across both paths.
    LocalSurfaceFlowSnapshot dryFlow = magmaFlow;
    dryFlow.mobileDepthMeters = {0.0f, 0.0f, 0.0f, 0.0f};
    dryFlow.hasActiveMobileFlow = false;
    DynamicFlowCellTemplate dryTemplate = hotInteriorTemplate;
    dryTemplate.blendWeight = 0.0f;
    SampledSurfaceCell dryGeneral{};
    const bool dryParity = compareFastAndGeneral(dryFlow, dryTemplate, snowyBaseCell, dryGeneral);
    const bool dryPreserved = unpackSurfaceSnowIceCoverFromSafeFloat(dryGeneral.packedMatteAlbedo) == 1.0f &&
                              dryGeneral.opticalProperties.snowIceCover == 1.0f;

    const bool passed = hotParity && hotCleared && quenchedParity && quenchedCleared && edgeParity && edgeCleared &&
                        outerParity && outerCleared && dryParity && dryPreserved;
    std::printf("  [magma-optics-parity] hot=%d/%d quenched750K=%d/%d edge=%d/%d outer=%d/%d dry=%d/%d\n",
                hotParity ? 1 : 0, hotCleared ? 1 : 0, quenchedParity ? 1 : 0, quenchedCleared ? 1 : 0,
                edgeParity ? 1 : 0, edgeCleared ? 1 : 0, outerParity ? 1 : 0, outerCleared ? 1 : 0, dryParity ? 1 : 0,
                dryPreserved ? 1 : 0);
    return passed;
}

// Verifies Task 2 smooth SWE Water shoreline continuity: Pass 1 solid terrain on separated Water patches uses
// continuous high-resolution solidBedElevationMeters across wetWeightSum crossing 0.42 (zero 0.3-0.6 m blocky square
// notch!) while preserving Lekner-Dorf swash wetness darkening, Pass 2 water elevation uses wet-corner-only values
// (never pulled upward onto dry beach corners), and Magma elevation blending stays untouched.
[[nodiscard]] bool verifyWaterShorelinePassContinuityAndWetOnlyElevation() {
    const glm::vec3 wetWaterAlbedo{0.02f, 0.06f, 0.12f};
    const glm::vec3 drySandAlbedo{0.46f, 0.40f, 0.31f};
    LocalSurfaceFlowSnapshot waterShore{};
    waterShore.fluidKind = SurfaceFlowFluidKind::Water;
    waterShore.gridSideCells = 2U;
    waterShore.cellSpacingMeters = 2.0;
    waterShore.halfExtentMeters = 2.0;
    waterShore.hasActiveMobileFlow = true;
    waterShore.surfaceElevationMeters = {0.0, 0.80, 0.0, 0.80};
    waterShore.mobileDepthMeters = {0.40f, 0.0f, 0.40f, 0.0f};
    waterShore.temperatureKelvin = {288.0f, 290.0f, 288.0f, 290.0f};
    waterShore.matteAlbedoRgb = {wetWaterAlbedo, drySandAlbedo, wetWaterAlbedo, drySandAlbedo};
    waterShore.initialWaterMask = {1U, 0U, 1U, 0U};

    bool passOneContinuous = true;
    bool passTwoWetOnly = true;
    bool drySwashWettingPreserved = false;
    double maximumPassOneErrorMeters = 0.0;
    double maximumPassTwoErrorMeters = 0.0;

    constexpr std::array<float, 8U> probeWeightsEast{0.15f, 0.40f, 0.55f, 0.575f, 0.585f, 0.65f, 0.80f, 1.0f};
    for (const float weightEast : probeWeightsEast) {
        const double continuousBedElevationMeters = -0.40 + 0.90 * static_cast<double>(weightEast);
        const bool staticallySubmerged = continuousBedElevationMeters < 0.0;
        DynamicFlowCellTemplate cellTemplate{
            .southWestIndex = 0U,
            .weightEast = weightEast,
            .weightSouth = 0.5f,
            .blendWeight = 1.0f,
            .baseElevationMeters = staticallySubmerged ? 0.0 : continuousBedElevationMeters,
            .baseTemperatureKelvin = 290.0f,
            .baseMatteAlbedoRgb = drySandAlbedo,
            .oceanSurfaceDecomposition =
                OceanAndSeaIceSurfaceDecomposition{
                    .solidBedElevationMeters = continuousBedElevationMeters,
                    .effectiveWaterDepthMeters = staticallySubmerged ? -continuousBedElevationMeters : 0.0,
                    .planetaryWaterDepthMeters = staticallySubmerged ? -continuousBedElevationMeters : 0.0,
                    .waterSurfaceReferenceElevationMeters = 0.0,
                    .dryBedAlbedoRgb = drySandAlbedo,
                    .hasWater = staticallySubmerged,
                    .hasNearbyWaterSurface = true,
                },
        };
        const SampledSurfaceCell baseCell{
            .column = makeSurfaceVoxelColumn(cellTemplate.baseElevationMeters),
            .surfaceTemperatureKelvin = 290.0f,
            .matteAlbedoRgb = drySandAlbedo,
        };
        PackedAlbedoCache albedoCache{};
        double evaluatedElevationMeters = cellTemplate.baseElevationMeters;
        TranslucentWaterSample cellWaterSample{};
        const SampledSurfaceCell evaluatedCell = evaluateDynamicFlowCell(
            waterShore, cellTemplate, baseCell, albedoCache, &evaluatedElevationMeters, &cellWaterSample, true);
        double resolvedOpaqueElevationMeters = 0.0;
        const SampledSurfaceCell opaqueCell = resolveOpaquePassSolidCellForTranslucentWater(
            evaluatedCell, evaluatedElevationMeters, cellWaterSample, &resolvedOpaqueElevationMeters);
        const double cellElevationError = std::abs(resolvedOpaqueElevationMeters - continuousBedElevationMeters);
        maximumPassOneErrorMeters = std::max(maximumPassOneErrorMeters, cellElevationError);
        passOneContinuous = passOneContinuous && cellElevationError < 1.0e-6 &&
                            opaqueCell.column.topLayer == makeSurfaceVoxelColumn(continuousBedElevationMeters).topLayer;

        TranslucentWaterSample cornerWaterSample{};
        const float rawCornerElevationMeters =
            evaluateDynamicFlowCornerElevationMeters(waterShore, cellTemplate, &cornerWaterSample, false);
        const double resolvedCornerElevationMeters = resolveOpaquePassElevationForTranslucentWater(
            static_cast<double>(rawCornerElevationMeters), cornerWaterSample);
        const double cornerElevationError = std::abs(resolvedCornerElevationMeters - continuousBedElevationMeters);
        maximumPassOneErrorMeters = std::max(maximumPassOneErrorMeters, cornerElevationError);
        passOneContinuous = passOneContinuous && cornerElevationError < 1.0e-6;

        const double wetWaterError = std::abs(cellWaterSample.liquidWaterElevationMeters - 0.0);
        const double cornerWetWaterError = std::abs(cornerWaterSample.liquidWaterElevationMeters - 0.0);
        maximumPassTwoErrorMeters = std::max({maximumPassTwoErrorMeters, wetWaterError, cornerWetWaterError});
        passTwoWetOnly = passTwoWetOnly && wetWaterError < 1.0e-6 && cornerWetWaterError < 1.0e-6;
        if (!cellWaterSample.hasWater && weightEast > 0.58f && weightEast < 0.70f) {
            drySwashWettingPreserved =
                drySwashWettingPreserved || (opaqueCell.matteAlbedoRgb.r < drySandAlbedo.r - 0.05f);
        }
    }

    // Verify all-dry fallback returns stillWaterReferenceElevationMeters (0.0 m) when hasNearbyWaterSurface is true,
    // and verify Magma mixed elevation blending remains exact 4-corner bilinear.
    LocalSurfaceFlowSnapshot magmaShore = waterShore;
    magmaShore.fluidKind = SurfaceFlowFluidKind::Magma;
    double magmaElevationMeters = 0.0;
    static_cast<void>(sampleLocalFlowGridAttributes(magmaShore, 0U, 1U, 2U, 3U, 0.5, 0.5, magmaElevationMeters));
    const bool magmaBilinearUntouched = std::abs(magmaElevationMeters - 0.40) < 1.0e-9;

    const bool passed = passOneContinuous && passTwoWetOnly && drySwashWettingPreserved && magmaBilinearUntouched;
    std::printf("  [water-shoreline-continuity] pass1MaxErr=%.6f m pass2MaxErr=%.6f m swashWet=%d magmaBilinear=%d\n",
                maximumPassOneErrorMeters, maximumPassTwoErrorMeters, drySwashWettingPreserved ? 1 : 0,
                magmaBilinearUntouched ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[water-shoreline-continuity] FAILED.\n");
    }
    return passed;
}

// Regression checks for progressive streaming & decoupled shore-wetting:
// 1. > 96 4 m continuous heightfield chunks converge cleanly under allowProgressiveStreaming = true without livelock.
// 2. Decoupled shore-wetting parity: (a) calm dry beach at waterReference + 0.15 m with mobileDepth == 0 keeps
//    omitOpaqueRoofPass == true with zero spurious wetting, (b) dry sub-waterline coastal depression (rawHeight < 0)
//    stays strictly dry matching evaluateDynamicFlowCell, (c) > 6 m tsunami flooding a dry terrace wets cleanly, and
//    (d) waterSurfaceWords-only 4 m decoupled entries are suppressed under progressive fallback ancestors.
[[nodiscard]] bool verifyProgressiveStreamingAndDecoupledShoreWetting(HighReliefColumnFixture& fixture) {
    // 1. > 96 4 m continuous heightfield chunks under progressive streaming.
    SurfaceExplorer streamingExplorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(streamingExplorer, fixture.radiusMeters);
    streamingExplorer.flying = true;
    streamingExplorer.altitudeMeters = 25.0;
    streamingExplorer.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};

    std::vector<glm::vec4> fineChunks;
    fineChunks.reserve(128U);
    for (int rowIndex = 0; rowIndex < 8; ++rowIndex) {
        for (int columnIndex = 0; columnIndex < 16; ++columnIndex) {
            fineChunks.emplace_back(static_cast<float>(columnIndex * 4), static_cast<float>(rowIndex * 4), 4.0f, 0.0f);
        }
    }

    auto baseRelief = std::make_shared<const SurfaceRelief>(fixture.relief);
    SurfaceChunkGeometryCache progressiveCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;

    const auto allEntriesAreHeightfields = [&]() noexcept {
        if (resolvedEntries.size() != fineChunks.size()) {
            return false;
        }
        for (const CachedSurfaceChunkGeometry* entry : resolvedEntries) {
            if (entry == nullptr || entry->roofKind != SurfaceChunkRoofKind::Heightfield ||
                entry->heightfieldRoofWords.size() != heightfieldSurfaceChunkDrawWords) {
                return false;
            }
        }
        return true;
    };

    progressiveCache.beginFrame(0.0, true);
    progressiveCache.resolveStaticChunks(fineChunks, streamingExplorer, fixture.radiusMeters, baseRelief.get(), nullptr,
                                         resolvedEntries, remeshedCount);
    const bool initialHeightfieldsReady = remeshedCount == fineChunks.size() && allEntriesAreHeightfields();

    std::vector<glm::vec4> shiftedFineChunks;
    shiftedFineChunks.reserve(128U);
    for (int rowIndex = 0; rowIndex < 8; ++rowIndex) {
        for (int columnIndex = 0; columnIndex < 16; ++columnIndex) {
            shiftedFineChunks.emplace_back(static_cast<float>(256 + columnIndex * 4), static_cast<float>(rowIndex * 4),
                                           4.0f, 0.0f);
        }
    }
    int progressiveConvergenceFrames = 0;
    for (int frameIndex = 1; frameIndex <= 6; ++frameIndex) {
        progressiveCache.beginFrame(static_cast<double>(frameIndex) * 0.016, true);
        progressiveCache.resolveStaticChunks(shiftedFineChunks, streamingExplorer, fixture.radiusMeters,
                                             baseRelief.get(), nullptr, resolvedEntries, remeshedCount);
        if (allEntriesAreHeightfields()) {
            progressiveConvergenceFrames = frameIndex;
            break;
        }
    }
    progressiveCache.beginFrame(0.20, true);
    progressiveCache.resolveStaticChunks(shiftedFineChunks, streamingExplorer, fixture.radiusMeters, baseRelief.get(),
                                         nullptr, resolvedEntries, remeshedCount);
    const bool steadyIdle = remeshedCount == 0U && allEntriesAreHeightfields();
    const bool progressiveStreamingPassed =
        initialHeightfieldsReady && progressiveConvergenceFrames > 0 && progressiveConvergenceFrames <= 6 && steadyIdle;

    // 2a & 2b. Direct cell-level parity: dry beach at waterReference + 0.15 m with mobileDepth == 0 (no spurious
    // wetting)
    //          and dry sub-waterline coastal depression (rawHeight = -1.5 m < 0, wetCornerWeight = 0.25 -> stays dry).
    const glm::vec3 dryBeachAlbedo{0.48f, 0.46f, 0.44f};
    const SampledSurfaceCell dryBeachBaseCell{
        .column = makeSurfaceVoxelColumn(12.15),
        .surfaceTemperatureKelvin = 288.0f,
        .matteAlbedoRgb = dryBeachAlbedo,
        .packedMatteAlbedo = packSurfaceMatteAlbedoToSafeFloat(dryBeachAlbedo, 0.0f, 0.0f),
    };
    const DynamicFlowCellTemplate calmBeachTemplate{
        .southWestIndex = 0U,
        .weightEast = 0.5f,
        .weightSouth = 0.5f,
        .blendWeight = 1.0f,
        .baseElevationMeters = 12.15,
        .baseTemperatureKelvin = 288.0f,
        .baseMatteAlbedoRgb = dryBeachAlbedo,
        .oceanSurfaceDecomposition =
            OceanAndSeaIceSurfaceDecomposition{
                .solidBedElevationMeters = 12.15,
                .waterSurfaceReferenceElevationMeters = 12.0,
                .dryBedAlbedoRgb = dryBeachAlbedo,
                .hasWater = false,
                .hasNearbyWaterSurface = true,
            },
    };
    LocalSurfaceFlowSnapshot dryCoastalPatch{};
    dryCoastalPatch.fluidKind = SurfaceFlowFluidKind::Water;
    dryCoastalPatch.gridSideCells = 2U;
    dryCoastalPatch.cellSpacingMeters = 2.0;
    dryCoastalPatch.halfExtentMeters = 2.0;
    dryCoastalPatch.hasActiveMobileFlow = true;
    dryCoastalPatch.surfaceElevationMeters = {12.15, 12.15, 12.15, 12.15};
    dryCoastalPatch.mobileDepthMeters = {0.0f, 0.0f, 0.0f, 0.0f};
    dryCoastalPatch.temperatureKelvin = {288.0f, 288.0f, 288.0f, 288.0f};
    dryCoastalPatch.matteAlbedoRgb = {dryBeachAlbedo, dryBeachAlbedo, dryBeachAlbedo, dryBeachAlbedo};
    dryCoastalPatch.initialWaterMask = {0U, 0U, 0U, 0U};

    const EvaluatedDynamicIceFreeWaterSample calmBeachSample =
        evaluateDynamicIceFreeWaterSampleOnly(dryCoastalPatch, calmBeachTemplate, false, false);
    SampledSurfaceCell unusedWettedCell{};
    const bool calmBeachWetted =
        evaluateDynamicShoreWettedOpaqueCell(calmBeachTemplate, dryBeachBaseCell, calmBeachSample, unusedWettedCell);
    PackedAlbedoCache referenceAlbedoCache{};
    const SampledSurfaceCell calmBeachDirectCell =
        evaluateDynamicFlowCell(dryCoastalPatch, calmBeachTemplate, dryBeachBaseCell, referenceAlbedoCache);
    const bool calmBeachCellPassed = calmBeachSample.effectiveBlendWeight == 0.0 &&
                                     !calmBeachSample.waterSample.hasWater && !calmBeachWetted &&
                                     calmBeachDirectCell.packedMatteAlbedo == dryBeachBaseCell.packedMatteAlbedo &&
                                     calmBeachDirectCell.opticalProperties.wetness == 0.0f;

    // Chunk-level calm coastline cache hit: omitOpaqueRoofPass == true on both 4 m voxel and 8 m heightfield chunks.
    auto calmGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, fixture.radiusMeters);
    const std::size_t calmCellCount = calmGrid->totalCellCount;
    std::vector<double> calmElevations(calmCellCount, 12.15);
    std::vector<double> calmTemperatures(calmCellCount, 288.0);
    std::vector<glm::vec3> calmAlbedos(calmCellCount, dryBeachAlbedo);
    PlanetarySurfaceRelief calmPlanetary = buildPlanetarySurfaceRelief(calmGrid, fixture.radiusMeters, calmElevations,
                                                                       calmTemperatures, calmAlbedos, true);
    calmPlanetary.isUniformElevation = false;
    calmPlanetary.hydrosphere.cellWaterDepthMeters.assign(calmCellCount, 0.0f);
    calmPlanetary.hydrosphere.cellWaterSurfaceElevationMeters.assign(calmCellCount, 12.0);
    calmPlanetary.hydrosphere.cellSurfaceIceFraction.assign(calmCellCount, 0.0f);
    calmPlanetary.hydrosphere.cellSeaIceThicknessMeters.assign(calmCellCount, 0.0f);
    std::size_t beachCellIndex = 0U;
    double closestDryCoordinateX = 2.0;
    for (std::size_t cellIndex = 0U; cellIndex < calmCellCount; ++cellIndex) {
        const auto& cellDirection = calmGrid->cellDirections[cellIndex];
        if (cellDirection.coordinateX < 0.0) {
            calmPlanetary.cellElevationsMeters[cellIndex] = 10.0;
            calmPlanetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(10.0);
            calmPlanetary.hydrosphere.cellWaterDepthMeters[cellIndex] = 2.0f;
        } else if (cellDirection.coordinateZ > 0.5 && cellDirection.coordinateX < closestDryCoordinateX) {
            closestDryCoordinateX = cellDirection.coordinateX;
            beachCellIndex = cellIndex;
        }
    }
    refreshPlanetarySurfaceReliefBounds(calmPlanetary);
    const auto& beachDirection = calmGrid->cellDirections[beachCellIndex];
    const SurfaceExplorer beachExplorer = placeSurfaceExplorer(
        glm::normalize(glm::dvec3{beachDirection.coordinateX, beachDirection.coordinateY, beachDirection.coordinateZ}));
    auto calmBeachFlow = std::make_shared<LocalSurfaceFlowSnapshot>();
    calmBeachFlow->fluidKind = SurfaceFlowFluidKind::Water;
    calmBeachFlow->planetRadiusMeters = fixture.radiusMeters;
    calmBeachFlow->gridSideCells = 16U;
    calmBeachFlow->cellSpacingMeters = 4.0;
    calmBeachFlow->halfExtentMeters = 32.0;
    calmBeachFlow->edgeBlendMarginMeters = 8.0;
    calmBeachFlow->centerDirectionUnit = beachExplorer.up;
    calmBeachFlow->eastAxisUnit = beachExplorer.east;
    calmBeachFlow->southAxisUnit = beachExplorer.south;
    calmBeachFlow->minimumNormalDot = 0.99;
    calmBeachFlow->hasActiveMobileFlow = true;
    calmBeachFlow->patchRevision = 1U;
    const std::size_t patchCells = 16U * 16U;
    calmBeachFlow->surfaceElevationMeters.assign(patchCells, 12.15);
    calmBeachFlow->mobileDepthMeters.assign(patchCells, 0.0f);
    calmBeachFlow->temperatureKelvin.assign(patchCells, 288.0f);
    calmBeachFlow->matteAlbedoRgb.assign(patchCells, dryBeachAlbedo);
    calmBeachFlow->initialWaterMask.assign(patchCells, 0U);
    calmBeachFlow->minimumElevationMeters = 12.0;
    calmBeachFlow->maximumElevationMeters = 12.15;

    const SurfaceRelief calmBeachRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(calmPlanetary),
        .localFlow = calmBeachFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    CachedDynamicChunkBase calmFourMeterBase{};
    buildDynamicChunkBase(calmFourMeterBase, glm::vec4{0.0f, 0.0f, 4.0f, 0.0f}, calmBeachRelief,
                          calmBeachRelief.planetaryCells.get(), *calmBeachFlow, beachExplorer, fixture.radiusMeters);
    CachedDynamicChunkBase calmEightMeterBase{};
    buildDynamicContinuousHeightfieldBase(calmEightMeterBase, glm::vec4{0.0f, 0.0f, 8.0f, 0.0f}, calmBeachRelief,
                                          calmBeachRelief.planetaryCells.get(), *calmBeachFlow, beachExplorer,
                                          fixture.radiusMeters);
    CachedSurfaceChunkGeometry calmFourMeterBaked{};
    bakeDynamicWaterHeightfieldFromStaticBase(calmFourMeterBaked, calmFourMeterBase, *calmBeachFlow, true);
    CachedSurfaceChunkGeometry calmEightMeterBaked{};
    bakeDynamicWaterHeightfieldFromStaticBase(calmEightMeterBaked, calmEightMeterBase, *calmBeachFlow, true);
    const bool calmChunkStaticCacheHitPassed =
        calmFourMeterBaked.omitOpaqueRoofPass && calmEightMeterBaked.omitOpaqueRoofPass;

    // 2b. Dry sub-waterline coastal depression (rawHeight = -1.5 m < 0) bordering a drained initially-water cell
    //     (wetCornerWeight = 0.25 -> effectiveBlend > 0, mobileDepth == 0 -> isDryCoastalWaterCell == true).
    LocalSurfaceFlowSnapshot drainedShorePatch = dryCoastalPatch;
    drainedShorePatch.surfaceElevationMeters = {12.0, 10.5, 10.5, 10.5};
    drainedShorePatch.mobileDepthMeters = {0.0f, 0.0f, 0.0f, 0.0f};
    drainedShorePatch.initialWaterMask = {1U, 0U, 0U, 0U};
    DynamicFlowCellTemplate depressionTemplate = calmBeachTemplate;
    depressionTemplate.baseElevationMeters = 10.5;
    depressionTemplate.oceanSurfaceDecomposition.solidBedElevationMeters = 10.5;
    SampledSurfaceCell depressionBaseCell = dryBeachBaseCell;
    depressionBaseCell.column = makeSurfaceVoxelColumn(10.5);
    const EvaluatedDynamicIceFreeWaterSample depressionSample =
        evaluateDynamicIceFreeWaterSampleOnly(drainedShorePatch, depressionTemplate, false, false);
    const bool depressionWetted = evaluateDynamicShoreWettedOpaqueCell(depressionTemplate, depressionBaseCell,
                                                                       depressionSample, unusedWettedCell);
    const SampledSurfaceCell depressionDirectCell =
        evaluateDynamicFlowCell(drainedShorePatch, depressionTemplate, depressionBaseCell, referenceAlbedoCache);
    const bool subWaterlineDepressionDryPassed =
        depressionSample.effectiveBlendWeight > 0.0 && depressionSample.isDryCoastalWaterCell &&
        !depressionSample.waterSample.hasWater && !depressionWetted &&
        depressionDirectCell.packedMatteAlbedo == depressionBaseCell.packedMatteAlbedo &&
        depressionDirectCell.opticalProperties.wetness == 0.0f;

    // 2c. Advisory #3: > 6 m tsunami flooding a high dry terrace (built with hasPotentialDynamicShoreWetting == false).
    PlanetarySurfaceRelief terracePlanetary = calmPlanetary;
    for (std::size_t cellIndex = 0U; cellIndex < calmCellCount; ++cellIndex) {
        if (calmGrid->cellDirections[cellIndex].coordinateX >= 0.0) {
            terracePlanetary.cellElevationsMeters[cellIndex] = 20.0;
            terracePlanetary.cellColumns[cellIndex] = makeSurfaceVoxelColumn(20.0);
        }
    }
    refreshPlanetarySurfaceReliefBounds(terracePlanetary);
    const SurfaceRelief terraceRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(terracePlanetary),
        .localFlow = calmBeachFlow,
        .baseRevision = 1U,
        .revision = 1U,
    };
    CachedDynamicChunkBase terraceFourMeterBase{};
    buildDynamicChunkBase(terraceFourMeterBase, glm::vec4{0.0f, 0.0f, 4.0f, 0.0f}, terraceRelief,
                          terraceRelief.planetaryCells.get(), *calmBeachFlow, beachExplorer, fixture.radiusMeters);
    CachedDynamicChunkBase terraceEightMeterBase{};
    buildDynamicContinuousHeightfieldBase(terraceEightMeterBase, glm::vec4{0.0f, 0.0f, 8.0f, 0.0f}, terraceRelief,
                                          terraceRelief.planetaryCells.get(), *calmBeachFlow, beachExplorer,
                                          fixture.radiusMeters);
    auto tsunamiFlow = std::make_shared<LocalSurfaceFlowSnapshot>(*calmBeachFlow);
    tsunamiFlow->patchRevision = 2U;
    tsunamiFlow->surfaceElevationMeters.assign(patchCells, 22.0);
    tsunamiFlow->mobileDepthMeters.assign(patchCells, 2.0f);
    tsunamiFlow->maximumElevationMeters = 22.0;
    tsunamiFlow->peakWaveHeightMeters = 10.0;
    CachedSurfaceChunkGeometry tsunamiFourMeterBaked{};
    bakeDynamicWaterHeightfieldFromStaticBase(tsunamiFourMeterBaked, terraceFourMeterBase, *tsunamiFlow, true);
    CachedSurfaceChunkGeometry tsunamiEightMeterBaked{};
    bakeDynamicWaterHeightfieldFromStaticBase(tsunamiEightMeterBaked, terraceEightMeterBase, *tsunamiFlow, true);
    const bool highTsunamiWettedPassed =
        terraceFourMeterBase.staticWaterHeightfieldOpaquePass &&
        !terraceFourMeterBase.staticWaterHeightfieldOpaquePass->hasPotentialDynamicShoreWetting &&
        terraceEightMeterBase.staticWaterHeightfieldOpaquePass &&
        !terraceEightMeterBase.staticWaterHeightfieldOpaquePass->hasPotentialDynamicShoreWetting &&
        !tsunamiFourMeterBaked.omitOpaqueRoofPass && !tsunamiEightMeterBaked.omitOpaqueRoofPass &&
        !tsunamiFourMeterBaked.waterSurfaceWords.empty() && !tsunamiEightMeterBaked.waterSurfaceWords.empty();

    // 2d. Decoupled waterSurfaceWords-only 4 m entry is suppressed cleanly under progressive fallback ancestors.
    CachedSurfaceChunkGeometry decoupledWaterOnlyEntry{};
    decoupledWaterOnlyEntry.omitOpaqueRoofPass = true;
    decoupledWaterOnlyEntry.waterSurfaceWords.assign(waterSurfaceChunkDrawWords, glm::vec4{0.0f});
    decoupledWaterOnlyEntry.waterSurfaceWords[0U] = glm::vec4{8.0f, 4.0f, 4.0f, 0.0f};
    glm::vec4 recoveredChunk{};
    std::vector<const CachedSurfaceChunkGeometry*> waterFilterList{&decoupledWaterOnlyEntry};
    const std::array<SurfaceChunkCacheKey, 1U> fallbackCover{
        SurfaceChunkCacheKey{.westMeters = 0, .northMeters = 0, .edgeMeters = 128, .encodedEdgeFlags = 0U},
    };
    const bool waterHeaderRecovered = readCachedSurfaceEntryChunkHeader(decoupledWaterOnlyEntry, recoveredChunk) &&
                                      recoveredChunk == glm::vec4{8.0f, 4.0f, 4.0f, 0.0f};
    filterEntriesCoveredByStaticFallback(waterFilterList, fallbackCover);
    const bool decoupledWaterSuppressedPassed = waterHeaderRecovered && waterFilterList.empty();

    const bool passed = progressiveStreamingPassed && calmBeachCellPassed && calmChunkStaticCacheHitPassed &&
                        subWaterlineDepressionDryPassed && highTsunamiWettedPassed && decoupledWaterSuppressedPassed;
    std::printf("  [progressive-shore-wetting] streaming=%d(frames=%d) calmBeach=%d/%d subWaterlineDry=%d "
                "tsunamiTerrace=%d decoupledWaterFallback=%d\n",
                progressiveStreamingPassed ? 1 : 0, progressiveConvergenceFrames, calmBeachCellPassed ? 1 : 0,
                calmChunkStaticCacheHitPassed ? 1 : 0, subWaterlineDepressionDryPassed ? 1 : 0,
                highTsunamiWettedPassed ? 1 : 0, decoupledWaterSuppressedPassed ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[progressive-shore-wetting] FAILED.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyEdgePreservingHeightfieldSlopeLimiter() {
    constexpr float planetRadiusMeters = 6'371'000.0f;

    // 1. Gentle slopes (< 15.2 deg angular kink) must be bitwise identical to symmetric central differences.
    const auto verifyGentleBitExact = [](float backwardElevation, float centerElevation, float forwardElevation,
                                         float inverseSpacing) noexcept {
        const float slopeBackward = (centerElevation - backwardElevation) * inverseSpacing;
        const float slopeForward = (forwardElevation - centerElevation) * inverseSpacing;
        const float centralSlope = 0.5f * (slopeBackward + slopeForward);
        const float limitedSlope =
            evaluateEdgePreservingAxisSlope(backwardElevation, centerElevation, forwardElevation, inverseSpacing);
        return std::bit_cast<std::uint32_t>(limitedSlope) == std::bit_cast<std::uint32_t>(centralSlope);
    };
    const bool gentleFlatBitExact = verifyGentleBitExact(10.0f, 10.0f, 10.0f, 0.5f);
    const bool gentleDuneLipBitExact = verifyGentleBitExact(10.0f, 10.0f, 10.48f, 0.5f);
    const bool gentleRampBitExact = verifyGentleBitExact(10.0f, 10.20f, 10.64f, 0.5f);

    // 2. Sharp cliff escarpment lip reduces plateau normal bleed by > 40% (55% at full kink weight).
    constexpr float cliffInverseSpacing = 0.25f;
    const float cliffLipCentralSlope =
        0.5f * ((40.0f - 40.0f) * cliffInverseSpacing + (0.0f - 40.0f) * cliffInverseSpacing);
    const float cliffLipLimitedSlope = evaluateEdgePreservingAxisSlope(40.0f, 40.0f, 0.0f, cliffInverseSpacing);
    const float plateauBleedReduction = 1.0f - std::abs(cliffLipLimitedSlope) / std::abs(cliffLipCentralSlope);
    const bool cliffLipSharpened = plateauBleedReduction > 0.40f && cliffLipLimitedSlope < 0.0f;

    // 3. Planar steep cliff (slopeBackward == slopeForward == 4.0, ~76 deg) preserves exact slope with zero distortion.
    const float planarSteepCliffSlope = evaluateEdgePreservingAxisSlope(0.0f, 16.0f, 32.0f, cliffInverseSpacing);
    const bool planarSteepPreserved = std::abs(planarSteepCliffSlope - 4.0f) < 1.0e-6f;

    // 4. Equal-LOD shared border across a steep cliff kink maintains 0.000 deg normal continuity and ignores
    //    uninitialized diagonal ghost corners (-1,-1), (17,-1), (-1,17), (17,17).
    const auto buildSyntheticCliffChunk = [](float originWestMeters, float diagonalPoisonMeters) {
        std::vector<glm::vec4> words(heightfieldSurfaceChunkDrawWords, glm::vec4{0.0f});
        words[0U] = glm::vec4{originWestMeters, 0.0f, 64.0f, 0.0f};
        constexpr float spacingMeters = 4.0f;
        const auto writeElevation = [&](int cornerX, int cornerY, float elevationMeters) {
            const std::size_t paddedIndex = static_cast<std::size_t>(cornerY + 1) * heightfieldPaddedVerticesPerSide +
                                            static_cast<std::size_t>(cornerX + 1);
            words[2U + paddedIndex / 4U][static_cast<glm::length_t>(paddedIndex % 4U)] = elevationMeters;
        };
        for (int cornerY = -1; cornerY <= static_cast<int>(cellsPerSurfaceChunkSide) + 1; ++cornerY) {
            for (int cornerX = -1; cornerX <= static_cast<int>(cellsPerSurfaceChunkSide) + 1; ++cornerX) {
                const bool isDiagonalCorner =
                    (cornerX == -1 || cornerX == static_cast<int>(cellsPerSurfaceChunkSide) + 1) &&
                    (cornerY == -1 || cornerY == static_cast<int>(cellsPerSurfaceChunkSide) + 1);
                if (isDiagonalCorner) {
                    writeElevation(cornerX, cornerY, diagonalPoisonMeters);
                    continue;
                }
                const float worldEastMeters = originWestMeters + static_cast<float>(cornerX) * spacingMeters;
                const float worldSouthMeters = static_cast<float>(cornerY) * spacingMeters;
                const float plateauElevation =
                    worldEastMeters <= 64.0f ? 42.0f : std::max(0.0f, 42.0f - 4.0f * (worldEastMeters - 64.0f));
                writeElevation(cornerX, cornerY, plateauElevation + 0.08f * worldSouthMeters);
            }
        }
        return words;
    };

    const auto westCliffChunk = buildSyntheticCliffChunk(0.0f, 0.0f);
    const auto eastCliffChunk = buildSyntheticCliffChunk(64.0f, 9'999.0f);
    constexpr double degreesPerRadian = 180.0 / std::numbers::pi;
    double maximumBorderNormalAngleDegrees = 0.0;
    for (int stepY = 0; stepY <= static_cast<int>(cellsPerSurfaceChunkSide); ++stepY) {
        const glm::vec3 westNormal = evaluateBakedHeightfieldCornerNormal(
            westCliffChunk, {static_cast<int>(cellsPerSurfaceChunkSide), stepY}, planetRadiusMeters);
        const glm::vec3 eastNormal =
            evaluateBakedHeightfieldCornerNormal(eastCliffChunk, {0, stepY}, planetRadiusMeters);
        const glm::dvec3 westDouble = glm::normalize(glm::dvec3(westNormal));
        const glm::dvec3 eastDouble = glm::normalize(glm::dvec3(eastNormal));
        const double angleDegrees =
            std::atan2(glm::length(glm::cross(westDouble, eastDouble)), glm::dot(westDouble, eastDouble)) *
            degreesPerRadian;
        maximumBorderNormalAngleDegrees = std::max(maximumBorderNormalAngleDegrees, angleDegrees);
    }

    const bool borderContinuous = maximumBorderNormalAngleDegrees <= 1.0e-5;
    const bool passed = gentleFlatBitExact && gentleDuneLipBitExact && gentleRampBitExact && cliffLipSharpened &&
                        planarSteepPreserved && borderContinuous;
    std::printf("  [edge-preserving-normals] gentleBitExact=%d/%d/%d cliffBleedReduction=%.1f%% planar76deg=%.4f "
                "borderMaxAngleDiff=%.6f deg\n",
                gentleFlatBitExact ? 1 : 0, gentleDuneLipBitExact ? 1 : 0, gentleRampBitExact ? 1 : 0,
                plateauBleedReduction * 100.0f, planarSteepCliffSlope, maximumBorderNormalAngleDegrees);
    if (!passed) {
        std::fprintf(stderr, "[edge-preserving-normals] FAILED.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyProgressiveLandingAndForegroundConvergence(HighReliefColumnFixture& fixture) {
    const double radiusMeters = fixture.radiusMeters;
    const auto baseRelief = std::make_shared<const SurfaceRelief>(fixture.relief);
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfAngle = std::tan(0.5f * verticalFieldOfView);
    constexpr float aspectRatio = 16.0f / 9.0f;

    const auto buildExplorerAndVisibleChunks = [&](glm::dvec3 siteDirection, SurfaceExplorer& explorerOut,
                                                   std::vector<glm::vec4>& visibleChunksOut) {
        explorerOut = placeSurfaceExplorer(siteDirection);
        alignTerrainChart(explorerOut, radiusMeters);
        explorerOut.flying = true;
        explorerOut.altitudeMeters = 20.0;
        explorerOut.yawRadians = 0.0;
        explorerOut.pitchRadians = -0.32;
        SurfaceChunkStream stream{};
        updateSurfaceChunkStream(stream, explorerOut.chartMeters, explorerOut.altitudeMeters);
        const auto view = readSurfaceExplorerView(explorerOut, radiusMeters, baseRelief.get());
        SurfaceChunkCullingCache cullingCache{};
        selectVisibleSurfaceChunks(stream, view, radiusMeters, tangentHalfAngle, aspectRatio, visibleChunksOut,
                                   baseRelief.get(), &explorerOut, &cullingCache, nullptr);
    };

    SurfaceExplorer siteOneExplorer{};
    std::vector<glm::vec4> siteOneChunks;
    buildExplorerAndVisibleChunks(fixture.siteDirection, siteOneExplorer, siteOneChunks);

    const glm::dvec3 siteTwoDirection =
        glm::normalize(fixture.siteDirection + siteOneExplorer.east * (50.0 / radiusMeters));
    SurfaceExplorer siteTwoExplorer{};
    std::vector<glm::vec4> siteTwoChunks;
    buildExplorerAndVisibleChunks(siteTwoDirection, siteTwoExplorer, siteTwoChunks);

    const glm::dvec3 siteThreeDirection = glm::normalize(
        siteTwoDirection + siteTwoExplorer.east * (engine::surfaceExplorer::reanchorDistanceMeters / radiusMeters));
    SurfaceExplorer siteThreeExplorer{};
    std::vector<glm::vec4> siteThreeChunks;
    buildExplorerAndVisibleChunks(siteThreeDirection, siteThreeExplorer, siteThreeChunks);

    const SurfaceChunkCacheIdentity identityOne =
        makeSurfaceChunkCacheIdentity(siteOneExplorer, radiusMeters, baseRelief.get(), 1U);
    const SurfaceChunkCacheIdentity identityTwo =
        makeSurfaceChunkCacheIdentity(siteTwoExplorer, radiusMeters, baseRelief.get(), 2U);
    const SurfaceChunkCacheIdentity identityThree =
        makeSurfaceChunkCacheIdentity(siteThreeExplorer, radiusMeters, baseRelief.get(), 2U);
    const bool identityPolicyPassed = !isChartReanchorIdentityTransition(identityOne, identityTwo) &&
                                      isChartReanchorIdentityTransition(identityTwo, identityThree);

    core::WorkQueue workQueue(4U);
    SurfaceChunkGeometryCache cache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;

    // 1. Synchronous initial landing at site 1 (generation 1, allowProgressiveStreaming = false) bakes 100% on frame 0.
    cache.setLandingGeneration(1U);
    cache.beginFrame(0.0, false);
    cache.resolveStaticChunks(siteOneChunks, siteOneExplorer, radiusMeters, baseRelief.get(), &workQueue,
                              resolvedEntries, remeshedCount);
    const bool initialLandingComplete = siteOneChunks.size() > 200U && remeshedCount == siteOneChunks.size() &&
                                        resolvedEntries.size() == siteOneChunks.size() &&
                                        cache.lastStaticFallbackAncestors().empty() &&
                                        !cache.hasPendingProgressiveChunks();

    // 2. Progressive re-entry 50 m away with incremented landingGeneration (generation 2, allowProgressiveStreaming =
    //    true) keeps frame 0 non-blocking via progressive coarse-cover streaming rather than baking all 200+ chunks.
    cache.setLandingGeneration(2U);
    cache.beginFrame(0.016, true);
    cache.resolveStaticChunks(siteTwoChunks, siteTwoExplorer, radiusMeters, baseRelief.get(), &workQueue,
                              resolvedEntries, remeshedCount);
    const bool nearbyReentrySynchronous = siteTwoChunks.size() > 200U && remeshedCount > 0U &&
                                          remeshedCount < siteTwoChunks.size() && !resolvedEntries.empty() &&
                                          cache.hasPendingProgressiveChunks();

    // 3. Real continuous flight re-anchor (generation unchanged = 2, shift = reanchorDistanceMeters = 16,384 m): verify
    //    graded disjoint cover (<= 128 m within 512 m, never 4096 m), foreground-first priority, bounded frame-0 work,
    //    and full convergence.
    SurfaceChunkGeometryMap emptyEntries;
    std::vector<glm::vec4> previewCoverChunks;
    std::vector<SurfaceChunkCacheKey> previewCoverKeys;
    collectMissingCoarseCoverChunks(siteThreeChunks, emptyEntries, siteThreeExplorer.chartMeters, previewCoverChunks,
                                    previewCoverKeys);
    const std::size_t previewCoverCount = previewCoverKeys.size();
    bool coverBoxesStrictlyDisjoint = previewCoverCount > 0U && previewCoverCount < 120U;
    for (std::size_t firstIndex = 0U; coverBoxesStrictlyDisjoint && firstIndex < previewCoverKeys.size();
         ++firstIndex) {
        const SurfaceChunkCacheKey& firstBox = previewCoverKeys[firstIndex];
        for (std::size_t secondIndex = 0U; secondIndex < previewCoverKeys.size(); ++secondIndex) {
            if (firstIndex == secondIndex) {
                continue;
            }
            const SurfaceChunkCacheKey& secondBox = previewCoverKeys[secondIndex];
            if (firstBox.edgeMeters > secondBox.edgeMeters && secondBox.westMeters >= firstBox.westMeters &&
                secondBox.westMeters + secondBox.edgeMeters <= firstBox.westMeters + firstBox.edgeMeters &&
                secondBox.northMeters >= firstBox.northMeters &&
                secondBox.northMeters + secondBox.edgeMeters <= firstBox.northMeters + firstBox.edgeMeters) {
                coverBoxesStrictlyDisjoint = false;
                break;
            }
        }
    }

    std::size_t immediateForegroundChunkCount = 0U;
    double minimumForegroundDistanceSquared = std::numeric_limits<double>::infinity();
    std::vector<glm::vec4> budgetTestChunks = siteThreeChunks;
    std::vector<SurfaceChunkCacheKey> budgetTestKeys;
    budgetTestKeys.reserve(siteThreeChunks.size());
    for (const glm::vec4 chunk : siteThreeChunks) {
        budgetTestKeys.push_back(makeSurfaceChunkCacheKey(chunk));
        const double distanceSquared = squaredChunkDistanceToObserver(chunk, siteThreeExplorer.chartMeters);
        if (chunk.z <= immediateForegroundMaximumEdgeMeters &&
            distanceSquared <= immediateForegroundRadiusMeters * immediateForegroundRadiusMeters) {
            ++immediateForegroundChunkCount;
            minimumForegroundDistanceSquared = std::min(minimumForegroundDistanceSquared, distanceSquared);
        }
    }
    bool foregroundSelectionOrderedFirst = immediateForegroundChunkCount > 0U;
    if (foregroundSelectionOrderedFirst) {
        std::vector<glm::vec4> singleSelectionChunks = siteThreeChunks;
        std::vector<SurfaceChunkCacheKey> singleSelectionKeys = budgetTestKeys;
        selectBudgetedMissingStaticChunks(singleSelectionChunks, singleSelectionKeys, siteThreeExplorer.chartMeters,
                                          1U);
        const double chosenDistanceSquared =
            squaredChunkDistanceToObserver(singleSelectionChunks.front(), siteThreeExplorer.chartMeters);
        foregroundSelectionOrderedFirst = singleSelectionChunks.size() == 1U &&
                                          singleSelectionChunks.front().z <= immediateForegroundMaximumEdgeMeters &&
                                          chosenDistanceSquared <= minimumForegroundDistanceSquared + 1.0e-6;
        selectBudgetedMissingStaticChunks(budgetTestChunks, budgetTestKeys, siteThreeExplorer.chartMeters,
                                          immediateForegroundChunkCount);
        for (const glm::vec4 selectedChunk : budgetTestChunks) {
            if (!(selectedChunk.z <= immediateForegroundMaximumEdgeMeters &&
                  squaredChunkDistanceToObserver(selectedChunk, siteThreeExplorer.chartMeters) <=
                      immediateForegroundRadiusMeters * immediateForegroundRadiusMeters)) {
                foregroundSelectionOrderedFirst = false;
                break;
            }
        }
    }

    cache.beginFrame(0.032, true);
    cache.resolveStaticChunks(siteThreeChunks, siteThreeExplorer, radiusMeters, baseRelief.get(), &workQueue,
                              resolvedEntries, remeshedCount);
    const std::size_t frameZeroRemeshedCount = remeshedCount;
    const bool frameZeroProgressiveBounded =
        siteThreeChunks.size() > staticProgressiveChunkBudgetPerFrame && frameZeroRemeshedCount > 0U &&
        frameZeroRemeshedCount < siteThreeChunks.size() &&
        frameZeroRemeshedCount <= staticProgressiveChunkBudgetPerFrame + previewCoverCount &&
        cache.hasPendingProgressiveChunks();

    int maximumNearFallbackEdgeMeters = 0;
    for (const glm::vec4 chunk : siteThreeChunks) {
        if (squaredChunkDistanceToObserver(chunk, siteThreeExplorer.chartMeters) >=
            nearCoarseCoverRadiusMeters * nearCoarseCoverRadiusMeters) {
            continue;
        }
        const int westMeters = static_cast<int>(std::lround(chunk.x));
        const int northMeters = static_cast<int>(std::lround(chunk.y));
        const int edgeMeters = static_cast<int>(std::lround(chunk.z));
        for (const SurfaceChunkCacheKey& ancestor : cache.lastStaticFallbackAncestors()) {
            if (ancestor.edgeMeters >= edgeMeters && westMeters >= ancestor.westMeters &&
                westMeters + edgeMeters <= ancestor.westMeters + ancestor.edgeMeters &&
                northMeters >= ancestor.northMeters &&
                northMeters + edgeMeters <= ancestor.northMeters + ancestor.edgeMeters) {
                maximumNearFallbackEdgeMeters = std::max(maximumNearFallbackEdgeMeters, ancestor.edgeMeters);
            }
        }
    }
    const bool nearCoverClampedTo128Meters = maximumNearFallbackEdgeMeters <= nearCoarseCoverMinimumEdgeMeters;

    int convergenceFrames = 0;
    for (int frameIndex = 1; frameIndex <= 32; ++frameIndex) {
        cache.beginFrame(0.032 + static_cast<double>(frameIndex) * 0.016, true);
        cache.resolveStaticChunks(siteThreeChunks, siteThreeExplorer, radiusMeters, baseRelief.get(), &workQueue,
                                  resolvedEntries, remeshedCount);
        if (!cache.hasPendingProgressiveChunks()) {
            convergenceFrames = frameIndex;
            break;
        }
    }
    const bool convergedCleanly = convergenceFrames > 0 && convergenceFrames <= 32 &&
                                  cache.lastStaticFallbackAncestors().empty() &&
                                  resolvedEntries.size() == siteThreeChunks.size();

    cache.beginFrame(1.0, true);
    cache.resolveStaticChunks(siteThreeChunks, siteThreeExplorer, radiusMeters, baseRelief.get(), &workQueue,
                              resolvedEntries, remeshedCount);
    const bool postConvergenceIdle = remeshedCount == 0U && !cache.hasPendingProgressiveChunks();

    // 4. Reviewer B P3 #5: populateRegionalSurfaceGeometry uniform shortcut must respect live bolide & seismic edits.
    auto uniformGrid =
        derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    const std::size_t uniformCellCount = uniformGrid->totalCellCount;
    std::vector<double> uniformElevations(uniformCellCount, 0.0);
    std::vector<double> uniformTemperatures(uniformCellCount, 290.0);
    std::vector<glm::vec3> uniformAlbedos(uniformCellCount, {0.32f, 0.30f, 0.28f});
    PlanetarySurfaceRelief uniformPlanetary = buildPlanetarySurfaceRelief(uniformGrid, radiusMeters, uniformElevations,
                                                                          uniformTemperatures, uniformAlbedos, true);
    const auto uniformBaseRelief = std::make_shared<const SurfaceRelief>(SurfaceRelief{
        .reference = {},
        .planetaryCells = std::make_shared<const PlanetarySurfaceRelief>(std::move(uniformPlanetary)),
        .baseRevision = 1U,
        .revision = 1U,
    });
    const std::array<glm::vec4, 1U> uniformProbeChunk{glm::vec4{-8.0f, -8.0f, 16.0f, 0.0f}};
    RegionalSurfaceGeometry plainUniformGeometry{};
    populateRegionalSurfaceGeometry(plainUniformGeometry, uniformProbeChunk, siteOneExplorer, radiusMeters,
                                    uniformBaseRelief.get());
    const bool plainUniformUsedShortcut =
        plainUniformGeometry.chunkCount == 1U && plainUniformGeometry.heightfieldChunkCount == 0U;

    const auto bolideCatalog =
        simulation::crustalImpacts::resolveBolideSpeciesCatalog(simulation::thermodynamics::defaultComponentLaws());
    const auto bolideForecast = makeTestBolideCraterForecast(fixture.siteDirection, 9901U, 12.0f, 3.8f, 0.9f,
                                                             0.25 * std::numbers::pi, 1.8, 25'000.0);
    auto uniformBolideLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    uniformBolideLedger->ledgerRevision = 1U;
    uniformBolideLedger->thermalBucketRevision = 1U;
    uniformBolideLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(bolideForecast.impactTimestamp, 2.0);
    const bool bolideAppended = uniformBolideLedger->craters
                                    .append(engine::surfaceBolides::buildPersistentBolideCraterEdit(
                                        bolideForecast, radiusMeters, 290.0, bolideCatalog))
                                    .has_value();
    const auto uniformWithBolideRelief = attachLiveBolideCraterLedger(uniformBaseRelief, uniformBolideLedger);
    RegionalSurfaceGeometry bolideUniformGeometry{};
    populateRegionalSurfaceGeometry(bolideUniformGeometry, uniformProbeChunk, siteOneExplorer, radiusMeters,
                                    uniformWithBolideRelief.get());
    const bool bolideBypassedUniformShortcut =
        bolideAppended && bolideUniformGeometry.heightfieldChunkCount == 1U && bolideUniformGeometry.chunkCount == 0U;

    engine::seismicMechanics::PersistentSeismicFissureEdit uniformFissure{};
    uniformFissure.eventIdentifier = 9902U;
    uniformFissure.ruptureTimestamp = engine::surfaceBolides::ExactBolideTimestamp{20'000, 0.0};
    uniformFissure.centerDirectionUnit = siteOneExplorer.up;
    uniformFissure.strikeAxisUnit = siteOneExplorer.east;
    uniformFissure.crossAxisUnit = siteOneExplorer.south;
    uniformFissure.boundingCenterDirection = {siteOneExplorer.up.x, siteOneExplorer.up.y, siteOneExplorer.up.z};
    uniformFissure.planetRadiusMeters = radiusMeters;
    uniformFissure.boundingRadiusMeters = 20.0;
    uniformFissure.minimumNormalDot = std::cos(24.0 / radiusMeters);
    uniformFissure.halfLengthMeters = 9.0;
    uniformFissure.maximumHalfWidthMeters = 2.5;
    uniformFissure.maximumDepthMeters = 3.0;
    auto uniformSeismicLedger = std::make_shared<engine::seismicMechanics::LiveSeismicLedger>();
    uniformSeismicLedger->ledgerRevision = 1U;
    uniformSeismicLedger->thermalBucketRevision = 1U;
    uniformSeismicLedger->currentTimestamp =
        engine::surfaceBolides::advanceBolideTimestamp(uniformFissure.ruptureTimestamp, 2.0);
    const bool fissureAppended = uniformSeismicLedger->fissures.append(uniformFissure).has_value();
    const auto uniformWithSeismicRelief = attachLiveSeismicLedger(uniformBaseRelief, uniformSeismicLedger);
    RegionalSurfaceGeometry seismicUniformGeometry{};
    populateRegionalSurfaceGeometry(seismicUniformGeometry, uniformProbeChunk, siteOneExplorer, radiusMeters,
                                    uniformWithSeismicRelief.get());
    const bool seismicBypassedUniformShortcut = fissureAppended && seismicUniformGeometry.heightfieldChunkCount == 1U &&
                                                seismicUniformGeometry.chunkCount == 0U;

    const bool passed = identityPolicyPassed && initialLandingComplete && nearbyReentrySynchronous &&
                        coverBoxesStrictlyDisjoint && foregroundSelectionOrderedFirst && frameZeroProgressiveBounded &&
                        nearCoverClampedTo128Meters && convergedCleanly && postConvergenceIdle &&
                        plainUniformUsedShortcut && bolideBypassedUniformShortcut && seismicBypassedUniformShortcut;
    std::printf("  [progressive-landing] identity=%d init=%d reentry50m=%d cover=%zu(disjoint=%d maxNearFallback=%dm) "
                "foreground=%zu(ordered=%d) frame0Baked=%zu/%zu convergeFrames=%d idle=%d uniformGuard=%d/%d/%d\n",
                identityPolicyPassed ? 1 : 0, initialLandingComplete ? 1 : 0, nearbyReentrySynchronous ? 1 : 0,
                previewCoverCount, coverBoxesStrictlyDisjoint ? 1 : 0, maximumNearFallbackEdgeMeters,
                immediateForegroundChunkCount, foregroundSelectionOrderedFirst ? 1 : 0, frameZeroRemeshedCount,
                siteThreeChunks.size(), convergenceFrames, postConvergenceIdle ? 1 : 0,
                plainUniformUsedShortcut ? 1 : 0, bolideBypassedUniformShortcut ? 1 : 0,
                seismicBypassedUniformShortcut ? 1 : 0);
    if (!passed) {
        std::fprintf(stderr, "[progressive-landing] FAILED.\n");
    }
    return passed;
}

} // namespace

bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& graphicsDevice) {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        elevations[cellIndex] = 400.0 * grid->cellDirections[cellIndex].coordinateY;
    }

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, true);
    planetary.isUniformElevation = false;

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

    const glm::vec4 testChunk{10'240.0f, 0.0f, 1'024.0f, 0.0f};
    const SurfaceChunk streamChunk{10'240, 0, 1'024, 0U, 0U};

    // 1. Authoritative PlanetColumns relief resolves directly with zero cascade fallback and hits warm cache on reuse.
    SurfaceChunkGeometryCache chunkCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&testChunk, 1U}, explorer, radiusMeters, &relief, nullptr,
                                   resolvedEntries, remeshedCount);
    if (remeshedCount != 1U || resolvedEntries.size() != 1U || resolvedEntries[0U]->bakedWithNonBlockingFallback ||
        resolvedEntries[0U]->roofKind != SurfaceChunkRoofKind::Heightfield) {
        std::fprintf(stderr, "[self-healing] initial column-planet chunk bake failed (remeshed=%zu fallback=%d).\n",
                     remeshedCount,
                     (!resolvedEntries.empty() && resolvedEntries[0U]->bakedWithNonBlockingFallback) ? 1 : 0);
        return false;
    }

    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(std::span<const glm::vec4>{&testChunk, 1U}, explorer, radiusMeters, &relief, nullptr,
                                   resolvedEntries, remeshedCount);
    if (remeshedCount != 0U) {
        std::fprintf(stderr, "[self-healing] cached chunk unexpectedly remeshed again (%zu).\n", remeshedCount);
        return false;
    }

    // 2. Culling bounds resolve directly from authoritative relief without fallback bloat.
    SurfaceChunkCullingCache cullingCache{};
    cullingCache.frameCounter = 1U;
    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    resolveStreamChunkCullingBounds(std::span<const SurfaceChunk>{&streamChunk, 1U}, radiusMeters, -10'000.0, 10'000.0,
                                    relief.planetaryCells.get(), &explorer, &cullingCache, nullptr, resolvedBounds);
    if (resolvedBounds.size() != 1U || resolvedBounds[0U].bakedWithNonBlockingFallback ||
        !(resolvedBounds[0U].maximumElevationMeters >= resolvedBounds[0U].minimumElevationMeters)) {
        std::fprintf(stderr, "[self-healing] culling bounds check failed.\n");
        return false;
    }

    // 3. Verify @render/src/hdr-bloom prefilter directly: exact 0.0 on matte rock and sunlit snow vs rich fiery
    //    headroom on 1,800 K incandescent emission.
    const glm::vec3 sunlitRockBloom = evaluatePhysicalHdrBloomPrefilter(glm::vec3{0.42f, 0.40f, 0.38f});
    const glm::vec3 sunlitSnowBloom = evaluatePhysicalHdrBloomPrefilter(glm::vec3{0.82f, 0.84f, 0.86f});
    const glm::vec3 incandescent1800KelvinExposed = computePhysicalBlackbodyLinearColor(1800.0) * 0.94f;
    const glm::vec3 incandescent1800KelvinBloom =
        evaluatePhysicalHdrBloomPrefilter(incandescent1800KelvinExposed) * hdrBloomIntensity;
    if (sunlitRockBloom != glm::vec3{0.0f} || sunlitSnowBloom != glm::vec3{0.0f} ||
        !(incandescent1800KelvinBloom.r > 0.35f && incandescent1800KelvinBloom.r < 2.0f)) {
        std::fprintf(stderr, "[self-healing] hdr-bloom prefilter verification failed (rock=%.4f snow=%.4f hot=%.4f).\n",
                     sunlitRockBloom.r, sunlitSnowBloom.r, incandescent1800KelvinBloom.r);
        return false;
    }

    std::printf("  [self-healing] cullingSpan=%.1f m | warmHitRemeshes=%zu | bloom1800K=%.4f\n",
                resolvedBounds[0U].maximumElevationMeters - resolvedBounds[0U].minimumElevationMeters, remeshedCount,
                incandescent1800KelvinBloom.r);

    // 4. Run chart rebase continuity, symmetric ghost-border normals, crisp shoreline, selective bolide cache, and
    //    clipmap disjoint scroll / live bolide / cache identity checks.
    HighReliefColumnFixture highReliefFixture = buildHighReliefColumnFixture();
    return verifyChartRebaseContinuityAndGhostBorderNormals(highReliefFixture) &&
           verifyDynamicFlowCellCrispShoreline() && verifyDynamicWaterFullColumnDepthPreservation() &&
           verifyLiveBolideSelectiveChunkInvalidation(highReliefFixture) &&
           verifyClipmapDisjointScrollLiveBolidesAndCacheIdentity(highReliefFixture) &&
           verifyClipmapAndSurfaceHintInvarianceOnMixedGenerationEdge() &&
           verifySurfaceRendererFailedSubmissionRecovery(graphicsDevice, highReliefFixture) &&
           verifyHeightfieldCompactionAndCachingContracts() && verifyZeroWordSurfaceAttributePackingContract() &&
           verifyVolcanicAndDynamicMagmaOpticalContracts() && verifyWaterShorelinePassContinuityAndWetOnlyElevation() &&
           verifyProgressiveStreamingAndDecoupledShoreWetting(highReliefFixture) &&
           verifyEdgePreservingHeightfieldSlopeLimiter() &&
           verifyProgressiveLandingAndForegroundConvergence(highReliefFixture);
}

} // namespace derivean::application::test
