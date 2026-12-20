// Cohesive CPU contract verification suite (~420 lines): covers PlanetColumns chunk geometry cache hit stability and
// culling bounds, HDR bloom prefilter separation, alignTerrainChart rebase continuity, symmetric 19x19 ghost-border
// normal continuity, crisp dynamic-flow shoreline separation, and live bolide selective chunk invalidation.
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "hdr-bloom/fn/EvaluateHdrBloomPrefilter.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "regional-surface-geometry/fn/EvaluateHeightfieldChunkVertex.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/PlanSurfaceChunkSampling.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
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
    static_cast<void>(ledger->craters.append(engine::surfaceBolides::buildPersistentBolideCraterEdit(
        forecast, fixture.radiusMeters, 290.0, {0.14f, 0.13f, 0.12f}, catalog)));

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

    // 4. Run chart rebase continuity, symmetric ghost-border normals, crisp shoreline, and selective bolide cache.
    HighReliefColumnFixture highReliefFixture = buildHighReliefColumnFixture();
    return verifyChartRebaseContinuityAndGhostBorderNormals(highReliefFixture) &&
           verifyDynamicFlowCellCrispShoreline() && verifyLiveBolideSelectiveChunkInvalidation(highReliefFixture);
}

} // namespace derivean::application::test
