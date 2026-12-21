// Cohesive CPU contract verification suite (965 lines): covers PlanetColumns chunk geometry cache hit stability and
// culling bounds, HDR bloom prefilter separation, alignTerrainChart rebase continuity, symmetric 19x19 ghost-border
// normal continuity, crisp dynamic-flow shoreline separation, and live bolide selective chunk invalidation.
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "hdr-bloom/fn/EvaluateHdrBloomPrefilter.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "planet-surface/fn/SelectVisibleSurfaceChunks.hpp"
#include "regional-surface-geometry/fn/EvaluateHeightfieldChunkVertex.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/HashSurfaceChunkKeys.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-clipmap/fn/SampleClipmapTexel.hpp"
#include "surface-clipmap/fn/UpdateSurfaceClipmapRings.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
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
    std::vector<CellStratigraphySummary> stratigraphy(cellCount);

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
    catalog->cellImpactBurialFluenceCeiling.assign(cellCount, 0.0f);
    catalog->cellImpactDegradation.assign(cellCount, 0.0f);
    auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, *catalog));

    PlanetarySurfaceRelief planetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true, elevations, damages,
                                    stratigraphy, true, 1U, {}, catalog, spatialIndex);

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
    std::span<const CachedSurfaceChunkGeometry* const> entries, glm::vec3 cameraSurfacePoint,
    float radiusMeters) noexcept {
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
                const float firstElevation = evaluateBakedHeightfieldElevationMeters(
                    entry->heightfieldRoofWords, firstCorner, cameraSurfacePoint, radiusMeters);
                const float secondElevation = evaluateBakedHeightfieldElevationMeters(
                    neighbor->heightfieldRoofWords, secondCorner, cameraSurfacePoint, radiusMeters);
                metrics.maximumElevationDifferenceMeters =
                    std::max(metrics.maximumElevationDifferenceMeters,
                             static_cast<double>(std::abs(firstElevation - secondElevation)));

                const glm::vec3 firstNormal = evaluateBakedHeightfieldCornerNormal(
                    entry->heightfieldRoofWords, firstCorner, cameraSurfacePoint, radiusMeters);
                const glm::vec3 secondNormal = evaluateBakedHeightfieldCornerNormal(
                    neighbor->heightfieldRoofWords, secondCorner, cameraSurfacePoint, radiusMeters);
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
    double highEastMeters = 4'096.0;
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
        const glm::vec3 cameraSurfacePoint(projectSurfaceChart(explorer.chartMeters, radiusMeters));
        const auto cornerHeight = [&](int column, int row) noexcept {
            return evaluateBakedHeightfieldElevationMeters(baked.heightfieldRoofWords, {column, row},
                                                           cameraSurfacePoint, static_cast<float>(radiusMeters));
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
    const glm::vec3 normalCameraSurface(projectSurfaceChart(normalExplorer.chartMeters, radiusMeters));
    const auto normalMetrics =
        measureEqualSizeChunkBorderContinuity(normalEntries, normalCameraSurface, static_cast<float>(radiusMeters));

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
    engine::surfaceBolides::UpcomingBolideForecast forecast{};
    forecast.eventIdentifier = 9001U;
    forecast.impactTimestamp = engine::surfaceBolides::ExactBolideTimestamp{10'000, 0.0};
    forecast.impactTimeSeconds = 10'000.0;
    forecast.impactDirectionUnit = {fixture.siteDirection.x, fixture.siteDirection.y, fixture.siteDirection.z};
    forecast.projectileDiameterMeters = 2.0;
    forecast.projectileDensityKilogramsPerCubicMeter = 7870.0;
    forecast.projectileMassKilograms = 32'966.0;
    forecast.isMetallicIron = true;
    forecast.impactSpeedMetersPerSecond = 18'000.0;
    forecast.impactAngleRadians = 0.25 * std::numbers::pi;
    forecast.predictedCrater.centerDirectionX = static_cast<float>(forecast.impactDirectionUnit.coordinateX);
    forecast.predictedCrater.centerDirectionY = static_cast<float>(forecast.impactDirectionUnit.coordinateY);
    forecast.predictedCrater.centerDirectionZ = static_cast<float>(forecast.impactDirectionUnit.coordinateZ);
    forecast.predictedCrater.rimRadiusMeters = 14.0f;
    forecast.predictedCrater.excavationDepthMeters = 4.2f;
    forecast.predictedCrater.rimHeightMeters = 1.1f;
    forecast.predictedCrater.impactAngleRadians = static_cast<float>(forecast.impactAngleRadians);
    forecast.predictedPeakShockFloorTemperatureKelvin = 1950.0;

    auto ledger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>();
    ledger->ledgerRevision = 1U;
    ledger->thermalBucketRevision = 1U;
    ledger->currentTimestamp = forecast.impactTimestamp;
    static_cast<void>(ledger->craters.append(
        engine::surfaceBolides::buildPersistentBolideCraterEdit(forecast, fixture.radiusMeters, 290.0, catalog)));

    relief = attachLiveBolideCraterLedger(relief, ledger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t impactRemeshed = remeshedCount;

    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t steadyRemeshed = remeshedCount;

    auto cooledLedger = std::make_shared<engine::surfaceBolides::LiveBolideCraterLedger>(*ledger);
    cooledLedger->thermalBucketRevision = 2U;
    cooledLedger->currentTimestamp = engine::surfaceBolides::advanceBolideTimestamp(forecast.impactTimestamp, 60.0);
    relief = attachLiveBolideCraterLedger(relief, cooledLedger);
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t coolingRemeshed = remeshedCount;

    const bool passed = impactRemeshed == 1U && steadyRemeshed == 0U && coolingRemeshed == 1U;
    std::printf("  [bolide-cache] impactRemesh=%zu/2 | steadyRemesh=%zu/2 | coolingRemesh=%zu/2\n", impactRemeshed,
                steadyRemeshed, coolingRemeshed);
    if (!passed) {
        std::fprintf(stderr, "[bolide-cache] Selective live bolide chunk invalidation FAILED.\n");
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
    engine::surfaceBolides::UpcomingBolideForecast forecast{};
    forecast.eventIdentifier = 9055U;
    forecast.impactTimestamp = engine::surfaceBolides::ExactBolideTimestamp{10'000, 0.0};
    forecast.impactTimeSeconds = 10'000.0;
    forecast.impactDirectionUnit = {fixture.siteDirection.x, fixture.siteDirection.y, fixture.siteDirection.z};
    forecast.projectileDiameterMeters = 4.0;
    forecast.projectileDensityKilogramsPerCubicMeter = 7870.0;
    forecast.projectileMassKilograms = 263'728.0;
    forecast.isMetallicIron = true;
    forecast.impactSpeedMetersPerSecond = 18'000.0;
    forecast.impactAngleRadians = 0.5 * std::numbers::pi;
    forecast.predictedCrater.centerDirectionX = static_cast<float>(forecast.impactDirectionUnit.coordinateX);
    forecast.predictedCrater.centerDirectionY = static_cast<float>(forecast.impactDirectionUnit.coordinateY);
    forecast.predictedCrater.centerDirectionZ = static_cast<float>(forecast.impactDirectionUnit.coordinateZ);
    forecast.predictedCrater.rimRadiusMeters = 28.0f;
    forecast.predictedCrater.excavationDepthMeters = 8.4f;
    forecast.predictedCrater.rimHeightMeters = 2.2f;
    forecast.predictedCrater.impactAngleRadians = static_cast<float>(forecast.impactAngleRadians);
    forecast.predictedPeakShockFloorTemperatureKelvin = 1'950.0;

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
    std::vector<CellStratigraphySummary> stratigraphy(cellCount);

    auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    catalog->bombardmentSeed = 0x88ULL;
    catalog->referenceGravityMetersPerSecondSquared = 9.81;
    catalog->cellSurfaceGenerationId.assign(cellCount, 0U);
    catalog->cellSurfaceGenerationId[43U] = 1U;
    catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 0.0006F);
    catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0F);
    catalog->cellImpactBurialFluenceCeiling.assign(cellCount, 0.0F);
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
    PlanetarySurfaceRelief planetary =
        buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, temperatures, albedos, true, elevations, damages,
                                    stratigraphy, true, 0x88U, {}, catalog, spatialIndex);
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

} // namespace

bool verifySelfHealingChunkCacheAndCullingBounds(render::device::GraphicsDevice& /*graphicsDevice*/) {
    constexpr double radiusMeters = 6'371'000.0;
    auto grid = derivean::world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        elevations[cellIndex] = 400.0 * grid->cellDirections[cellIndex].coordinateY;
    }

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, true);
    planetary.usesCrustalSurfaceGrid = true;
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

    // 3. Verify @render/src/hdr-bloom prefilter directly: exact 0.0 on matte rock vs subtle glow on 1800 K emission.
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

    std::printf("  [self-healing] cullingSpan=%.1f m | warmHitRemeshes=%zu | bloom1800K=%.4f\n",
                resolvedBounds[0U].maximumElevationMeters - resolvedBounds[0U].minimumElevationMeters, remeshedCount,
                incandescent1800KelvinBloom.r);

    // 4. Run chart rebase continuity, symmetric ghost-border normals, crisp shoreline, selective bolide cache, and
    //    clipmap disjoint scroll / live bolide / cache identity checks.
    HighReliefColumnFixture highReliefFixture = buildHighReliefColumnFixture();
    return verifyChartRebaseContinuityAndGhostBorderNormals(highReliefFixture) &&
           verifyDynamicFlowCellCrispShoreline() && verifyLiveBolideSelectiveChunkInvalidation(highReliefFixture) &&
           verifyClipmapDisjointScrollLiveBolidesAndCacheIdentity(highReliefFixture) &&
           verifyClipmapAndSurfaceHintInvarianceOnMixedGenerationEdge();
}

} // namespace derivean::application::test
