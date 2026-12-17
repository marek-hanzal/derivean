// Cohesive CPU contract verification suite (~1,310 lines): covers cold->warm self-healing cache & culling bounds,
// async partial-load seam invariance (seams.log), alignTerrainChart rebase continuity (target.log), symmetric
// 19x19 ghost-border normal continuity (normals.log), standing SurfaceChunkStream Stage A/B/C working-set &
// Stage B/A cutoff normal-continuity bounds, and 4G-5d lockstep display-time temporal heightfield morphing.
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "crustal-impacts/fn/BuildImpactCraterSpatialIndex.hpp"
#include "crustal-impacts/fn/GenerateBolideImpactStream.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "hdr-bloom/fn/EvaluateHdrBloomPrefilter.hpp"
#include "planet-surface/fn/ComputeSurfaceChunkCullingBounds.hpp"
#include "planet-surface/fn/WarmRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/EvaluateRegionalCrustCascade.hpp"
#include "regional-crust-cascade/fn/RegionalCrossFaceBlending.hpp"
#include "regional-crust-cascade/fn/RegionalCubeSphereAddressing.hpp"
#include "regional-surface-geometry/fn/EvaluateHeightfieldChunkVertex.hpp"
#include "surface-bolides/fn/BuildDynamicBolideVoxels.hpp"
#include "surface-bolides/fn/ForecastUpcomingBolideImpacts.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-chunk-cache/fn/BakeContinuousHeightfieldChunk.hpp"
#include "surface-chunk-cache/fn/BlendHeightfieldChunkTransition.hpp"
#include "surface-chunk-cache/fn/CheckWarmRegionalCascade.hpp"
#include "surface-chunk-cache/fn/SampleDynamicFlowCell.hpp"
#include "surface-chunk-cache/service/SurfaceChunkGeometryCache.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-chunk-stream/schema/SurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/ProjectSurfaceChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluatePlanetaryCascadePoint.hpp"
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
#include <unordered_set>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
using namespace derivean::engine::regionalCrustCascade;
using namespace derivean::render::world;

struct HighReliefCascadeFixture {
    SurfaceRelief relief{};
    glm::dvec3 siteDirection{0.0, 0.0, 1.0};
    double radiusMeters = 6'371'000.0;
};

[[nodiscard]] HighReliefCascadeFixture buildHighReliefCascadeFixture() {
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

    auto crustalSurface = std::make_shared<simulation::crustalSurface::CrustalSurfaceState>();
    crustalSurface->subdivisionLevel = 4U;
    crustalSurface->mantleSubdivisionLevel = 2U;
    crustalSurface->cellCount = static_cast<std::uint32_t>(cellCount);
    crustalSurface->revision = 1U;
    crustalSurface->planetRadiusMeters = radiusMeters;
    crustalSurface->surfaceElevationMeters.resize(cellCount);
    for (std::size_t index = 0U; index < cellCount; ++index) {
        crustalSurface->surfaceElevationMeters[index] = static_cast<float>(elevations[index]);
    }
    crustalSurface->plateVelocityEastMetersPerSecond.assign(cellCount, 0.03f);
    crustalSurface->plateVelocityNorthMetersPerSecond.assign(cellCount, 0.01f);
    crustalSurface->plasticDamage = damages;
    crustalSurface->strainRateInvariantPerSecond.assign(cellCount, 2.0e-15f);
    crustalSurface->surfaceSkinTemperatureKelvin.assign(cellCount, 290.0f);
    crustalSurface->emplacedSurfaceFluidThicknessMeters.assign(cellCount, 0.0f);
    crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0f);
    for (std::uint32_t layerIndex = 0U; layerIndex < simulation::crustalSurface::crustalStratigraphyLayerCount;
         ++layerIndex) {
        crustalSurface->layerThicknessMeters[layerIndex].assign(cellCount, layerIndex == 0U ? 20'000.0f : 0.0f);
        crustalSurface->layerPrimarySpeciesKeys[layerIndex].assign(cellCount, 1U);
        crustalSurface->layerSecondarySpeciesKeys[layerIndex].assign(cellCount, 0U);
        crustalSurface->layerSecondaryFractionBytes[layerIndex].assign(cellCount, 0U);
    }
    crustalSurface->emplacedSurfaceFluidThicknessMeters[peakCellIndex] = 2'600.0f;
    crustalSurface->surfaceFluidHeatFluxWattsPerSquareMeter[peakCellIndex] = 0.0f;
    crustalSurface->layerThicknessMeters[simulation::crustalSurface::surfaceCapLayerIndex][peakCellIndex] = 2'600.0f;
    const auto& peakDirection = grid->cellDirections[peakCellIndex];

    auto catalog = std::make_shared<simulation::crustalImpacts::ImpactCraterCatalog>();
    catalog->bombardmentSeed = 42U;
    catalog->cellImpactFluencePerSquareKilometer.assign(cellCount, 18.0f);
    catalog->cellImpactBurialDepthMeters.assign(cellCount, 0.0f);
    catalog->cellImpactBurialFluenceCeiling.assign(cellCount, 0.0f);
    catalog->cellImpactDegradation.assign(cellCount, 0.0f);
    auto spatialIndex = std::make_shared<simulation::crustalImpacts::ImpactCraterSpatialIndex>(
        simulation::crustalImpacts::buildImpactCraterSpatialIndex(*grid, radiusMeters, *catalog));

    PlanetarySurfaceRelief planetary = buildPlanetarySurfaceRelief(
        grid, radiusMeters, elevations, temperatures, albedos, true, elevations, damages, stratigraphy, true, 1U);
    planetary.crustalSurface = crustalSurface;
    planetary.impactCatalog = catalog;
    planetary.impactSpatialIndex = spatialIndex;
    planetary.hasImpactCraters = true;
    planetary.usesCrustalSurfaceGrid = true;
    planetary.isUniformElevation = false;
    planetary.regionalCascadeCache = std::make_shared<RegionalCrustCascadeCache>();
    planetary.regionalCascadeCache->clear();

    const glm::dvec3 siteDirection{peakDirection.coordinateX, peakDirection.coordinateY, peakDirection.coordinateZ};
    return HighReliefCascadeFixture{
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

[[nodiscard]] bool verifyAsyncPartialLoadSeamContinuity(HighReliefCascadeFixture& fixture) {
    const auto& planetary = *fixture.relief.planetaryCells;
    const double radiusMeters = fixture.radiusMeters;
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, radiusMeters);
    explorer.flying = true;
    explorer.altitudeMeters = 400.0;
    explorer.lastObservedFlightVelocityMetersPerSecond = {200.0, 0.0};

    // Locate an actual Stage B cube-sphere tile boundary along chart +X so the equal-size chunk grid straddles it.
    const std::uint32_t stageBResolution = computeStageBGridResolution(radiusMeters);
    const auto tileKeyAtChart = [&](glm::dvec2 chartMeters) noexcept -> std::uint64_t {
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
        std::array<CrossFaceBlendCandidate, 3U> candidates{};
        const std::uint32_t count =
            collectCrossFaceBlendCandidates({unit.x, unit.y, unit.z}, stageBResolution, candidates);
        return count > 0U ? packRegionalCascadeTileKey(RegionalCrustTileStage::StageBMicro, candidates[0U].faceIndex,
                                                       candidates[0U].tileX, candidates[0U].tileY)
                          : 0U;
    };
    const std::uint64_t originTileKey = tileKeyAtChart({0.0, 0.0});
    int boundaryWestMeters = 0;
    for (int offsetMeters = 16; offsetMeters <= 5'000; offsetMeters += 16) {
        if (tileKeyAtChart({static_cast<double>(offsetMeters), 0.0}) != originTileKey) {
            boundaryWestMeters = offsetMeters;
            break;
        }
    }
    if (boundaryWestMeters == 0) {
        std::fprintf(stderr, "[seams] failed to locate a Stage B tile boundary within 5 km.\n");
        return false;
    }

    std::vector<glm::vec4> chunkGrid;
    chunkGrid.reserve(100U);
    constexpr int chunkEdgeMeters = 16;
    const int gridStartWest = boundaryWestMeters - 5 * chunkEdgeMeters;
    const int gridStartNorth = -5 * chunkEdgeMeters;
    for (int row = 0; row < 10; ++row) {
        for (int column = 0; column < 10; ++column) {
            chunkGrid.emplace_back(static_cast<float>(gridStartWest + column * chunkEdgeMeters),
                                   static_cast<float>(gridStartNorth + row * chunkEdgeMeters),
                                   static_cast<float>(chunkEdgeMeters), 0.0f);
        }
    }

    const glm::vec3 cameraSurfacePoint(projectSurfaceChart(explorer.chartMeters, radiusMeters));
    planetary.regionalCascadeCache->clear();
    SurfaceChunkGeometryCache chunkCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;

    // Pass 0: Empty cache at 200 m/s.
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount);
    const auto pass0Metrics =
        measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint, static_cast<float>(radiusMeters));
    std::vector<float> pass0WestCornerElevations;
    pass0WestCornerElevations.reserve(50U);
    for (int row = 0; row < 10; ++row) {
        for (int column = 0; column < 5; ++column) {
            const std::size_t entryIndex = static_cast<std::size_t>(row * 10 + column);
            pass0WestCornerElevations.push_back(
                evaluateBakedHeightfieldElevationMeters(resolvedEntries[entryIndex]->heightfieldRoofWords, {8, 8},
                                                        cameraSurfacePoint, static_cast<float>(radiusMeters)));
        }
    }

    // Pass 1: Warm ONLY the Stage B tile on the west side of the boundary (leaving the east side tile cold!).
    const auto sourceView = makeRegionalCrustSourceView(planetary);
    const glm::dvec3 westUnit =
        computeSurfaceChartDirection(explorer, {static_cast<double>(gridStartWest), 0.0}, radiusMeters);
    const core::Vector3Double westDirection{westUnit.x, westUnit.y, westUnit.z};
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, {}, {&westDirection, 1U}, nullptr);

    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount);
    const auto pass1Metrics =
        measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint, static_cast<float>(radiusMeters));
    double warmedReliefDeltaMeters = 0.0;
    std::size_t westSampleIndex = 0U;
    for (int row = 0; row < 10; ++row) {
        for (int column = 0; column < 5; ++column) {
            const std::size_t entryIndex = static_cast<std::size_t>(row * 10 + column);
            const float pass1Elevation =
                evaluateBakedHeightfieldElevationMeters(resolvedEntries[entryIndex]->heightfieldRoofWords, {8, 8},
                                                        cameraSurfacePoint, static_cast<float>(radiusMeters));
            warmedReliefDeltaMeters =
                std::max(warmedReliefDeltaMeters,
                         std::abs(static_cast<double>(pass1Elevation - pass0WestCornerElevations[westSampleIndex++])));
        }
    }

    // Pass 2: Unchanged cache at 200 m/s -> 0 remeshes and 0.000 m seam.
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount);
    const std::size_t pass2Remeshes = remeshedCount;

    // Pass 3: Speed drops below 150 m/s -> remaining cold chunks upgrade synchronously with 0.000 m seam.
    explorer.lastObservedFlightVelocityMetersPerSecond = {140.0, 0.0};
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount);
    const auto pass3Metrics =
        measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint, static_cast<float>(radiusMeters));
    bool anyFallbackRemaining = false;
    for (const CachedSurfaceChunkGeometry* entry : resolvedEntries) {
        anyFallbackRemaining = anyFallbackRemaining || entry->bakedWithNonBlockingFallback;
    }

    // Pass 4: Eviction / cache clear at 200 m/s -> consistent re-bake with 0.000 m seam.
    explorer.lastObservedFlightVelocityMetersPerSecond = {200.0, 0.0};
    planetary.regionalCascadeCache->clear();
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount);
    const auto pass4Metrics =
        measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint, static_cast<float>(radiusMeters));

    // Pass 5 (moving.log stress): Live multi-threaded WorkQueue(4) + concurrent background warm thread across 15 steps.
    core::WorkQueue workerPool(4U);
    double maximumLiveAsyncSeamMeters = 0.0;
    std::size_t liveAsyncCrackedSteps = 0U;
    for (int stepIndex = 0; stepIndex < 15; ++stepIndex) {
        explorer.chartMeters.x += 5.0;
        warmRegionalCrustCascadeForExplorer(&fixture.relief, explorer, radiusMeters, &workerPool);
        chunkCache.beginFrame();
        chunkCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, &workerPool, resolvedEntries,
                                       remeshedCount);
        const glm::vec3 stepCameraSurface(projectSurfaceChart(explorer.chartMeters, radiusMeters));
        const auto stepMetrics =
            measureEqualSizeChunkBorderContinuity(resolvedEntries, stepCameraSurface, static_cast<float>(radiusMeters));
        maximumLiveAsyncSeamMeters = std::max(maximumLiveAsyncSeamMeters, stepMetrics.maximumElevationDifferenceMeters);
        if (stepMetrics.maximumElevationDifferenceMeters > 0.001) {
            ++liveAsyncCrackedSteps;
        }
    }

    const bool passed = pass1Metrics.sharedEdgeCount == 180U && warmedReliefDeltaMeters > 10.0 &&
                        pass0Metrics.maximumElevationDifferenceMeters <= 0.001 &&
                        pass1Metrics.maximumElevationDifferenceMeters <= 0.001 &&
                        pass1Metrics.maximumNormalAngleDifferenceDegrees <= 0.01 && pass2Remeshes == 0U &&
                        !anyFallbackRemaining && pass3Metrics.maximumElevationDifferenceMeters <= 0.001 &&
                        pass4Metrics.maximumElevationDifferenceMeters <= 0.001 && liveAsyncCrackedSteps == 0U;
    std::printf("  [seams-probe] edges=%zu | warmedDelta=%.1f m | pass1MaxSeam=%.6f m (normal=%.4f deg) | "
                "pass2Remesh=%zu | pass3MaxSeam=%.6f m | pass4ClearSeam=%.6f m | liveAsync15StepsMaxSeam=%.6f m "
                "(cracked=%zu/15)\n",
                pass1Metrics.sharedEdgeCount, warmedReliefDeltaMeters, pass1Metrics.maximumElevationDifferenceMeters,
                pass1Metrics.maximumNormalAngleDifferenceDegrees, pass2Remeshes,
                pass3Metrics.maximumElevationDifferenceMeters, pass4Metrics.maximumElevationDifferenceMeters,
                maximumLiveAsyncSeamMeters, liveAsyncCrackedSteps);
    if (!passed) {
        std::fprintf(stderr, "[seams-probe] FAILED partial-load seam continuity check.\n");
    }
    return passed;
}

[[nodiscard]] bool verifyChartRebaseContinuityAndGhostBorderNormals(HighReliefCascadeFixture& fixture) {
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

    // Evaluate three target planet distances across the rebase: 3.04 km (Stage B), 4.75 km (B->A blend), 61 km (A->L7).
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

    // Pick high-contrast Stage B vs Stage A (3 km band) and Stage A vs L7 (58-64 km band) crater features to verify
    // non-vacuity independent of procedural crater placement shifts.
    glm::dvec3 nearTargetDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{3'042.0, 0.0}, radiusMeters);
    double stageBVsStageAContrastMeters = 0.0;
    std::uint32_t stageHint = invalidDelaunayTriangleHint;
    for (int eastStep = -3; eastStep <= 3; ++eastStep) {
        for (int southStep = -8; southStep <= 8; ++southStep) {
            const glm::dvec3 candidateDirection = computeSurfaceChartDirection(
                explorerBefore,
                explorerBefore.chartMeters +
                    glm::dvec2{3'042.0 + 120.0 * static_cast<double>(eastStep), 120.0 * static_cast<double>(southStep)},
                radiusMeters);
            const auto candidateDual =
                samplePlanetarySurfaceDualStageWithHint(planetary, candidateDirection, stageHint,
                                                        PlanetaryCascadeEvaluationMode::StageBToStageA, false, nullptr);
            const double contrastMeters =
                std::abs(candidateDual.primaryElevationMeters - candidateDual.secondaryElevationMeters);
            if (contrastMeters > stageBVsStageAContrastMeters) {
                stageBVsStageAContrastMeters = contrastMeters;
                nearTargetDirection = candidateDirection;
            }
        }
    }
    const glm::dvec3 midBlendDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{4'750.0, 0.0}, radiusMeters);
    glm::dvec3 farBlendDirection = computeSurfaceChartDirection(
        explorerBefore, explorerBefore.chartMeters + glm::dvec2{61'000.0, 0.0}, radiusMeters);
    double stageAVsBaseContrastMeters = 0.0;
    for (int eastStep = -3; eastStep <= 3; ++eastStep) {
        for (int southStep = -24; southStep <= 24; ++southStep) {
            const glm::dvec3 candidateDirection = computeSurfaceChartDirection(
                explorerBefore,
                explorerBefore.chartMeters + glm::dvec2{61'000.0 + 800.0 * static_cast<double>(eastStep),
                                                        1'000.0 * static_cast<double>(southStep)},
                radiusMeters);
            const auto candidateDual = samplePlanetarySurfaceDualStageWithHint(
                planetary, candidateDirection, stageHint, PlanetaryCascadeEvaluationMode::StageAToBase, false, nullptr);
            const double contrastMeters =
                std::abs(candidateDual.primaryElevationMeters - candidateDual.secondaryElevationMeters);
            if (contrastMeters > stageAVsBaseContrastMeters) {
                stageAVsBaseContrastMeters = contrastMeters;
                farBlendDirection = candidateDirection;
            }
        }
    }

    const float nearBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, nearTargetDirection, 64.0f);
    const float nearAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, nearTargetDirection, 64.0f);
    const double nearRowBefore = projectScreenRow(explorerBefore, nearTargetDirection, nearBeforeMeters);
    const double nearRowAfter = projectScreenRow(explorerAfter, nearTargetDirection, nearAfterMeters);
    const double nearScreenDeltaPixels = std::abs(nearRowAfter - nearRowBefore);

    const float midBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, midBlendDirection, 128.0f);
    const float midAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, midBlendDirection, 128.0f);
    const float farBeforeMeters = evaluateBakedElevationAtWorldDirection(explorerBefore, farBlendDirection, 2'048.0f);
    const float farAfterMeters = evaluateBakedElevationAtWorldDirection(explorerAfter, farBlendDirection, 2'048.0f);

    // Ghost-border symmetric normal continuity across equal-size 256 m chunks including the live [4500, 5000] m band.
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

    // Non-vacuity already measured directly while selecting the Stage B vs Stage A and Stage A vs L7 probes.
    const bool rebasePassed = nearScreenDeltaPixels <= 1.0 && std::abs(nearAfterMeters - nearBeforeMeters) <= 2.0f &&
                              std::abs(midAfterMeters - midBeforeMeters) <= 2.0f &&
                              std::abs(farAfterMeters - farBeforeMeters) <= 5.0f &&
                              stageBVsStageAContrastMeters > 10.0 && stageAVsBaseContrastMeters > 10.0;
    const bool normalsPassed = normalMetrics.sharedEdgeCount == 112U &&
                               normalMetrics.maximumTerrainSlopeDegrees > 1.0 &&
                               normalMetrics.maximumElevationDifferenceMeters <= 0.001 &&
                               normalMetrics.maximumNormalAngleDifferenceDegrees <= 0.01;
    std::printf("  [rebase-probe] 3kmDelta=%.4f m (%.4f px, B-vs-A=%.1f m) | 4.75kmDelta=%.4f m | "
                "61kmDelta=%.4f m (A-vs-L7=%.1f m)\n",
                std::abs(nearAfterMeters - nearBeforeMeters), nearScreenDeltaPixels, stageBVsStageAContrastMeters,
                std::abs(midAfterMeters - midBeforeMeters), std::abs(farAfterMeters - farBeforeMeters),
                stageAVsBaseContrastMeters);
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

// Verifies that a full standing SurfaceChunkStream (highSpeedFlight = false, including 16,384 m origin-touching chunks)
// stays strictly within bounded Stage A/B/C LRU capacities with zero eviction thrashing or rebuild livelock on Frame 2,
// and preserves equal-size chunk border & ghost-normal continuity across Stage B (~9.2 km) and Stage A (~68.2 km)
// cutoffs.
[[nodiscard]] bool verifyStandingSurfaceCascadeWorkingSetAndCutoffContinuity(HighReliefCascadeFixture& fixture) {
    const auto& planetary = *fixture.relief.planetaryCells;
    const double radiusMeters = fixture.radiusMeters;
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, radiusMeters);
    explorer.flying = false;
    explorer.altitudeMeters = 0.0;
    explorer.lastObservedFlightVelocityMetersPerSecond = {0.0, 0.0};

    // Build complete standing stream (4 m .. 4,194 km) plus quadtree-aligned 16,384 m chunks touching origin.
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters, explorer.altitudeMeters);
    std::vector<SurfaceChunk> standingStreamChunks;
    std::vector<glm::vec4> standingStaticChunks;
    standingStreamChunks.reserve(stream.chunks.size() + 4U);
    standingStaticChunks.reserve(stream.chunks.size() + 4U);
    for (const SurfaceChunk& chunk : stream.chunks) {
        standingStreamChunks.push_back(chunk);
        standingStaticChunks.emplace_back(static_cast<float>(chunk.westMeters), static_cast<float>(chunk.northMeters),
                                          static_cast<float>(chunk.edgeMeters),
                                          static_cast<float>(static_cast<unsigned>(chunk.coarseEdges) |
                                                             (static_cast<unsigned>(chunk.fineEdges) << 4U)));
    }
    constexpr std::array<glm::ivec2, 4U> coarseOriginOffsets{{
        {-16'384, -16'384},
        {0, -16'384},
        {-16'384, 0},
        {0, 0},
    }};
    for (const glm::ivec2 offset : coarseOriginOffsets) {
        standingStreamChunks.push_back(SurfaceChunk{offset.x, offset.y, 16'384, 0U, 0U});
        standingStaticChunks.emplace_back(static_cast<float>(offset.x), static_cast<float>(offset.y), 16'384.0f, 0.0f);
    }

    planetary.regionalCascadeCache->clear();
    const auto statsBeforeFrame1 = planetary.regionalCascadeCache->readStatistics();
    core::WorkQueue workerPool(4U);
    SurfaceChunkCullingCache cullingCache{};
    cullingCache.frameCounter = 1U;
    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    resolveStreamChunkCullingBounds(standingStreamChunks, radiusMeters, -10'000.0, 10'000.0, &planetary, &explorer,
                                    &cullingCache, &workerPool, resolvedBounds);

    SurfaceChunkGeometryCache chunkCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t frame1RemeshedCount = 0U;
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(standingStaticChunks, explorer, radiusMeters, &fixture.relief, &workerPool,
                                   resolvedEntries, frame1RemeshedCount);
    const auto statsAfterFrame1 = planetary.regionalCascadeCache->readStatistics();
    const std::uint64_t frame1StageAMisses = statsAfterFrame1.stageAMisses - statsBeforeFrame1.stageAMisses;
    const std::uint64_t frame1StageBMisses = statsAfterFrame1.stageBMisses - statsBeforeFrame1.stageBMisses;
    const std::uint64_t frame1StageCMisses = statsAfterFrame1.stageCMisses - statsBeforeFrame1.stageCMisses;

    std::unordered_set<std::uint64_t> uniqueStageATiles;
    std::unordered_set<std::uint64_t> uniqueStageBTiles;
    std::unordered_set<std::uint64_t> uniqueStageCTiles;
    const auto recordTileKeys = [&](std::span<const std::uint64_t> keys) {
        for (const std::uint64_t packedKey : keys) {
            RegionalCrustTileStage stage{};
            std::uint8_t faceIndex = 0U;
            std::uint32_t tileX = 0U;
            std::uint32_t tileY = 0U;
            unpackRegionalCascadeTileKey(packedKey, stage, faceIndex, tileX, tileY);
            if (stage == RegionalCrustTileStage::StageAMacro) {
                uniqueStageATiles.insert(packedKey);
            } else if (stage == RegionalCrustTileStage::StageBMicro) {
                uniqueStageBTiles.insert(packedKey);
            } else if (stage == RegionalCrustTileStage::StageCOutcrop) {
                uniqueStageCTiles.insert(packedKey);
            }
        }
    };
    for (const SurfaceChunkCullingBounds& bounds : resolvedBounds) {
        recordTileKeys(bounds.touchedCascadeTileKeys);
    }
    for (const CachedSurfaceChunkGeometry* entry : resolvedEntries) {
        if (entry != nullptr) {
            recordTileKeys(entry->touchedCascadeTileKeys);
        }
    }

    // Simulate worst-case bounded cascade LRU eviction while standing: cached authoritative chunks & bounds must hold
    // with 0 remeshes and 0 additional Stage A / Stage B / Stage C misses on the next frame.
    planetary.regionalCascadeCache->clear();
    const auto statsBeforeFrame2 = planetary.regionalCascadeCache->readStatistics();
    ++cullingCache.frameCounter;
    resolveStreamChunkCullingBounds(standingStreamChunks, radiusMeters, -10'000.0, 10'000.0, &planetary, &explorer,
                                    &cullingCache, &workerPool, resolvedBounds);
    std::size_t frame2RemeshedCount = 0U;
    chunkCache.beginFrame();
    chunkCache.resolveStaticChunks(standingStaticChunks, explorer, radiusMeters, &fixture.relief, &workerPool,
                                   resolvedEntries, frame2RemeshedCount);
    const auto statsAfterFrame2 = planetary.regionalCascadeCache->readStatistics();
    const std::uint64_t frame2StageAMisses = statsAfterFrame2.stageAMisses - statsBeforeFrame2.stageAMisses;
    const std::uint64_t frame2StageBMisses = statsAfterFrame2.stageBMisses - statsBeforeFrame2.stageBMisses;
    const std::uint64_t frame2StageCMisses = statsAfterFrame2.stageCMisses - statsBeforeFrame2.stageCMisses;

    // Equal-size chunk border & normal continuity across StageBToStageA -> StageAOnly (~9.2 km) and
    // StageAToBase -> BaseOnly (~68.2 km), checked at both standing camera and an extreme chart corner.
    const auto verifyCutoffGrid = [&](int edgeMeters, int startColumn, int columnCount, int startRow, int rowCount,
                                      PlanetaryCascadeEvaluationMode innerMode,
                                      PlanetaryCascadeEvaluationMode outerMode,
                                      SharedEdgeAuditMetrics& worstMetricsOut) -> bool {
        std::vector<glm::vec4> gridChunks;
        gridChunks.reserve(static_cast<std::size_t>(columnCount * rowCount));
        bool sawInnerMode = false;
        bool sawOuterMode = false;
        for (int rowOffset = 0; rowOffset < rowCount; ++rowOffset) {
            for (int columnOffset = 0; columnOffset < columnCount; ++columnOffset) {
                const glm::vec4 chunk{static_cast<float>((startColumn + columnOffset) * edgeMeters),
                                      static_cast<float>((startRow + rowOffset) * edgeMeters),
                                      static_cast<float>(edgeMeters), 0.0f};
                const auto classified = classifyHeightfieldCascadeBand(&planetary, chunk, radiusMeters);
                sawInnerMode = sawInnerMode || (classified == innerMode);
                sawOuterMode = sawOuterMode || (classified == outerMode);
                gridChunks.push_back(chunk);
            }
        }
        SurfaceChunkGeometryCache gridCache;
        std::vector<const CachedSurfaceChunkGeometry*> gridEntries;
        std::size_t gridRemeshed = 0U;
        gridCache.beginFrame();
        gridCache.resolveStaticChunks(gridChunks, explorer, radiusMeters, &fixture.relief, &workerPool, gridEntries,
                                      gridRemeshed);
        const std::array<glm::dvec2, 2U> cameraPositions{{explorer.chartMeters, {2'800.0, 2'800.0}}};
        worstMetricsOut = {};
        for (const glm::dvec2 cameraPosition : cameraPositions) {
            const glm::vec3 cameraSurfacePoint(projectSurfaceChart(cameraPosition, radiusMeters));
            const auto metrics = measureEqualSizeChunkBorderContinuity(gridEntries, cameraSurfacePoint,
                                                                       static_cast<float>(radiusMeters));
            worstMetricsOut.sharedEdgeCount = metrics.sharedEdgeCount;
            worstMetricsOut.maximumElevationDifferenceMeters =
                std::max(worstMetricsOut.maximumElevationDifferenceMeters, metrics.maximumElevationDifferenceMeters);
            worstMetricsOut.maximumNormalAngleDifferenceDegrees = std::max(
                worstMetricsOut.maximumNormalAngleDifferenceDegrees, metrics.maximumNormalAngleDifferenceDegrees);
            worstMetricsOut.maximumTerrainSlopeDegrees =
                std::max(worstMetricsOut.maximumTerrainSlopeDegrees, metrics.maximumTerrainSlopeDegrees);
        }
        return sawInnerMode && sawOuterMode && worstMetricsOut.sharedEdgeCount > 0U &&
               worstMetricsOut.maximumElevationDifferenceMeters <= 0.001 &&
               worstMetricsOut.maximumNormalAngleDifferenceDegrees <= 0.01;
    };

    SharedEdgeAuditMetrics stageBCutoffMetrics{};
    const bool stageBCutoffPassed = verifyCutoffGrid(1'024, 7, 4, -2, 4, PlanetaryCascadeEvaluationMode::StageBToStageA,
                                                     PlanetaryCascadeEvaluationMode::StageAOnly, stageBCutoffMetrics);
    SharedEdgeAuditMetrics stageACutoffMetrics{};
    const bool stageACutoffPassed = verifyCutoffGrid(4'096, 15, 4, -2, 4, PlanetaryCascadeEvaluationMode::StageAToBase,
                                                     PlanetaryCascadeEvaluationMode::BaseOnly, stageACutoffMetrics);

    const bool workingSetPassed = uniqueStageATiles.size() <= stageALeastRecentlyUsedCapacity &&
                                  uniqueStageBTiles.size() <= stageBLeastRecentlyUsedCapacity &&
                                  uniqueStageCTiles.size() <= stageCLeastRecentlyUsedCapacity &&
                                  frame1StageAMisses > 0U && frame1StageAMisses <= 24U && frame1StageBMisses > 0U &&
                                  frame1StageBMisses <= 36U && frame1StageCMisses > 0U && frame1StageCMisses <= 24U &&
                                  frame2RemeshedCount == 0U && frame2StageAMisses == 0U && frame2StageBMisses == 0U &&
                                  frame2StageCMisses == 0U;
    std::printf(
        "  [standing-cascade] chunks=%zu uniqueTiles(A=%zu/%zu B=%zu/%zu C=%zu/%zu) | "
        "frame1Misses(A=%llu B=%llu C=%llu) | frame2(remesh=%zu misses=%llu/%llu/%llu) | "
        "stageBCutoffSeam=%.6f m (normal=%.4f deg) | stageACutoffSeam=%.6f m (normal=%.4f deg)\n",
        standingStaticChunks.size(), uniqueStageATiles.size(), stageALeastRecentlyUsedCapacity,
        uniqueStageBTiles.size(), stageBLeastRecentlyUsedCapacity, uniqueStageCTiles.size(),
        stageCLeastRecentlyUsedCapacity, static_cast<unsigned long long>(frame1StageAMisses),
        static_cast<unsigned long long>(frame1StageBMisses), static_cast<unsigned long long>(frame1StageCMisses),
        frame2RemeshedCount, static_cast<unsigned long long>(frame2StageAMisses),
        static_cast<unsigned long long>(frame2StageBMisses), static_cast<unsigned long long>(frame2StageCMisses),
        stageBCutoffMetrics.maximumElevationDifferenceMeters, stageBCutoffMetrics.maximumNormalAngleDifferenceDegrees,
        stageACutoffMetrics.maximumElevationDifferenceMeters, stageACutoffMetrics.maximumNormalAngleDifferenceDegrees);
    if (!workingSetPassed || !stageBCutoffPassed || !stageACutoffPassed) {
        std::fprintf(stderr, "[standing-cascade] FAILED (workingSet=%d stageBCutoff=%d stageACutoff=%d).\n",
                     workingSetPassed ? 1 : 0, stageBCutoffPassed ? 1 : 0, stageACutoffPassed ? 1 : 0);
        return false;
    }
    return true;
}

// Replicates DeRivean_Sky_review.md's 200 m/s async Stage B arrival scenario on a 10x10 grid of 128 m chunks:
// verifies lockstep display-time temporal cross-fading (working even while paused), exact 0.000000 m shared-edge
// seam & normal continuity across simultaneous and staggered mid-morph arrivals, culling-envelope union/tightening,
// and zero GPU re-uploads after completion.
[[nodiscard]] bool verifyLockstepTemporalHeightfieldTransition(HighReliefCascadeFixture& fixture) {
    const auto& planetary = *fixture.relief.planetaryCells;
    const double radiusMeters = fixture.radiusMeters;
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, radiusMeters);
    explorer.flying = true;
    explorer.altitudeMeters = 1'350.0;
    explorer.absoluteFlightElevationMeters = 1'350.0;
    explorer.synchronizedFlightAltitudeMeters = 1'350.0;
    explorer.hasAbsoluteFlightElevation = true;
    explorer.lastObservedFlightVelocityMetersPerSecond = {200.0, 0.0};

    const std::uint32_t stageBResolution = computeStageBGridResolution(radiusMeters);
    const auto stageBTileKeyAtChart = [&](glm::dvec2 chartMeters) noexcept -> std::uint64_t {
        const glm::dvec3 unit = computeSurfaceChartDirection(explorer, chartMeters, radiusMeters);
        std::array<CrossFaceBlendCandidate, 3U> candidates{};
        const std::uint32_t count =
            collectCrossFaceBlendCandidates({unit.x, unit.y, unit.z}, stageBResolution, candidates);
        return count > 0U ? packRegionalCascadeTileKey(RegionalCrustTileStage::StageBMicro, candidates[0U].faceIndex,
                                                       candidates[0U].tileX, candidates[0U].tileY)
                          : 0U;
    };
    const std::uint64_t originTileKey = stageBTileKeyAtChart({0.0, 0.0});
    int boundaryWestMeters = 0;
    for (int offsetMeters = 128; offsetMeters <= 5'120; offsetMeters += 128) {
        if (stageBTileKeyAtChart({static_cast<double>(offsetMeters), 0.0}) != originTileKey) {
            boundaryWestMeters = offsetMeters;
            break;
        }
    }
    if (boundaryWestMeters == 0) {
        std::fprintf(stderr, "[temporal-morph] failed to locate a Stage B tile boundary within 5 km.\n");
        return false;
    }

    constexpr int chunkEdgeMeters = 128;
    constexpr int gridSideChunks = 10;
    const int gridStartWest = boundaryWestMeters - (gridSideChunks / 2) * chunkEdgeMeters;
    const int gridStartNorth = -(gridSideChunks / 2) * chunkEdgeMeters;
    std::vector<glm::vec4> chunkGrid;
    std::vector<SurfaceChunk> streamGrid;
    chunkGrid.reserve(static_cast<std::size_t>(gridSideChunks * gridSideChunks));
    streamGrid.reserve(static_cast<std::size_t>(gridSideChunks * gridSideChunks));
    for (int row = 0; row < gridSideChunks; ++row) {
        for (int column = 0; column < gridSideChunks; ++column) {
            const int west = gridStartWest + column * chunkEdgeMeters;
            const int north = gridStartNorth + row * chunkEdgeMeters;
            chunkGrid.emplace_back(static_cast<float>(west), static_cast<float>(north),
                                   static_cast<float>(chunkEdgeMeters), 0.0f);
            streamGrid.push_back(SurfaceChunk{west, north, chunkEdgeMeters, 0U, 0U});
        }
    }

    // Position the paused explorer 2,300 m west of the grid center looking straight at the 10x10 patch (1080p, 62 deg).
    explorer.chartMeters = {static_cast<double>(boundaryWestMeters) - 2'300.0, 0.0};
    explorer.yawRadians = 0.5 * std::numbers::pi;
    explorer.pitchRadians = -std::atan2(1'350.0, 2'300.0);

    const auto view = readSurfaceExplorerView(explorer, radiusMeters, &fixture.relief);
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    constexpr float verticalFieldOfView = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const auto projection =
        engine::camera::computeReversedZProjectionMatrix(verticalFieldOfView, 1920.0f / 1080.0f, 0.06f, 4.0e6f);
    const glm::mat4 viewProjection = projection * glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));
    const glm::vec3 cameraSurfacePoint(projectSurfaceChart(explorer.chartMeters, radiusMeters));

    const auto projectChartPointToPixels = [&](glm::dvec2 chartMeters, double elevationMeters,
                                               glm::dvec2& screenPixelsOut) noexcept -> bool {
        const glm::dvec3 point = projectSurfaceChart(chartMeters, radiusMeters) +
                                 surfaceChartUp(chartMeters, radiusMeters) * elevationMeters;
        const glm::vec4 clip = viewProjection * glm::vec4(glm::vec3(point - view.eyeMeters), 1.0f);
        if (!(clip.w > 1.0e-3f)) {
            return false;
        }
        const double normalizedX = static_cast<double>(clip.x / clip.w);
        const double normalizedY = static_cast<double>(clip.y / clip.w);
        if (std::abs(normalizedX) > 1.0 || std::abs(normalizedY) > 1.0) {
            return false;
        }
        screenPixelsOut = {(0.5 + 0.5 * normalizedX) * 1920.0, (0.5 - 0.5 * normalizedY) * 1080.0};
        return true;
    };

    constexpr int sideCells = static_cast<int>(cellsPerSurfaceChunkSide);
    constexpr std::size_t verticesPerChunk = heightfieldVerticesPerSide * heightfieldVerticesPerSide;
    const auto captureElevations =
        [&](std::span<const CachedSurfaceChunkGeometry* const> entries) -> std::vector<float> {
        std::vector<float> elevations(entries.size() * verticesPerChunk, 0.0f);
        for (std::size_t chunkIndex = 0U; chunkIndex < entries.size(); ++chunkIndex) {
            const auto* entry = entries[chunkIndex];
            for (int row = 0; row <= sideCells; ++row) {
                for (int column = 0; column <= sideCells; ++column) {
                    const std::size_t vertexOffset =
                        static_cast<std::size_t>(row) * heightfieldVerticesPerSide + static_cast<std::size_t>(column);
                    elevations[chunkIndex * verticesPerChunk + vertexOffset] =
                        evaluateBakedHeightfieldElevationMeters(entry->heightfieldRoofWords, {column, row},
                                                                cameraSurfacePoint, static_cast<float>(radiusMeters));
                }
            }
        }
        return elevations;
    };

    const auto measureMaximumVisiblePixelJump = [&](std::span<const float> previousElevations,
                                                    std::span<const float> currentElevations) noexcept -> double {
        double maximumPixelJump = 0.0;
        const double spacingMeters = static_cast<double>(chunkEdgeMeters) / static_cast<double>(sideCells);
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkGrid.size(); ++chunkIndex) {
            const glm::dvec2 origin{static_cast<double>(chunkGrid[chunkIndex].x),
                                    static_cast<double>(chunkGrid[chunkIndex].y)};
            for (int row = 0; row <= sideCells; ++row) {
                for (int column = 0; column <= sideCells; ++column) {
                    const std::size_t flatIndex = chunkIndex * verticesPerChunk +
                                                  static_cast<std::size_t>(row) * heightfieldVerticesPerSide +
                                                  static_cast<std::size_t>(column);
                    const double previousHeight = static_cast<double>(previousElevations[flatIndex]);
                    const double currentHeight = static_cast<double>(currentElevations[flatIndex]);
                    if (std::abs(currentHeight - previousHeight) <= 1.0e-6) {
                        continue;
                    }
                    const glm::dvec2 chartPoint =
                        origin + glm::dvec2{static_cast<double>(column), static_cast<double>(row)} * spacingMeters;
                    glm::dvec2 previousPixels{};
                    glm::dvec2 currentPixels{};
                    if (projectChartPointToPixels(chartPoint, previousHeight, previousPixels) &&
                        projectChartPointToPixels(chartPoint, currentHeight, currentPixels)) {
                        maximumPixelJump = std::max(maximumPixelJump, glm::length(currentPixels - previousPixels));
                    }
                }
            }
        }
        return maximumPixelJump;
    };

    const auto sourceView = makeRegionalCrustSourceView(planetary);
    std::vector<core::Vector3Double> allGridDirections;
    std::vector<core::Vector3Double> westDirections;
    std::vector<core::Vector3Double> eastDirections;
    for (int row = 0; row <= gridSideChunks; row += 2) {
        for (int column = 0; column <= gridSideChunks; column += 2) {
            const double chartX = static_cast<double>(gridStartWest + column * chunkEdgeMeters);
            const double chartY = static_cast<double>(gridStartNorth + row * chunkEdgeMeters);
            const glm::dvec3 unit = computeSurfaceChartDirection(explorer, {chartX, chartY}, radiusMeters);
            const core::Vector3Double direction{unit.x, unit.y, unit.z};
            allGridDirections.push_back(direction);
            if (chartX < static_cast<double>(boundaryWestMeters)) {
                westDirections.push_back(direction);
            } else {
                eastDirections.push_back(direction);
            }
        }
    }

    // 1. Instant-swap baseline (displayTime disabled): Stage A warm, Stage B cold -> Stage B warm reproduces >15 px
    // pop.
    planetary.regionalCascadeCache->clear();
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, allGridDirections, {}, nullptr);
    SurfaceChunkGeometryCache baselineCache;
    std::vector<const CachedSurfaceChunkGeometry*> resolvedEntries;
    std::size_t remeshedCount = 0U;
    baselineCache.beginFrame();
    baselineCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                      remeshedCount);
    const std::vector<float> coldElevations = captureElevations(resolvedEntries);
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, {}, allGridDirections, nullptr);
    baselineCache.beginFrame();
    baselineCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                      remeshedCount);
    const std::vector<float> authoritativeTargetElevations = captureElevations(resolvedEntries);
    const double baselineInstantJumpPixels =
        measureMaximumVisiblePixelJump(coldElevations, authoritativeTargetElevations);

    // 2. Lockstep temporal morph at 60 FPS (1/60 s steps) while explorer & simulation are completely paused.
    planetary.regionalCascadeCache->clear();
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, allGridDirections, {}, nullptr);
    SurfaceChunkGeometryCache morphCache;
    SurfaceChunkCullingCache cullingCache{};
    std::vector<SurfaceChunkCullingBounds> resolvedBounds;
    constexpr double frameStepSeconds = 1.0 / 60.0;

    cullingCache.frameCounter = 1U;
    cullingCache.displayTimeSeconds = 0.0;
    resolveStreamChunkCullingBounds(streamGrid, radiusMeters, -10'000.0, 10'000.0, &planetary, &explorer, &cullingCache,
                                    nullptr, resolvedBounds);
    const std::vector<SurfaceChunkCullingBounds> coldBounds = resolvedBounds;

    morphCache.beginFrame(0.0);
    bool anyTransitionUpdated = false;
    morphCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                   remeshedCount, &anyTransitionUpdated);
    std::vector<float> previousElevations = captureElevations(resolvedEntries);

    // Frame 1 (t = 1/60 s): async Stage B warming completes across the entire 10x10 patch.
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, {}, allGridDirections, nullptr);

    double arrivalFrameJumpPixels = 0.0;
    double morphMaximumSingleFrameJumpPixels = 0.0;
    double morphMaximumSeamMeters = 0.0;
    double morphMaximumNormalDifferenceDegrees = 0.0;
    std::size_t uploadFrameCount = 0U;
    std::size_t postCompletionUploadCount = 0U;
    std::size_t totalUploadedBytes = 0U;
    bool cullingUnionActivatedOnArrival = false;
    bool cullingUnionCoversOldAndTarget = true;
    bool cullingUnionExpiredCleanly = false;
    bool transitionActiveOnArrival = false;
    bool transitionClearedAfterDuration = false;
    const std::size_t staticGridBytesPerUpload =
        chunkGrid.size() * heightfieldSurfaceChunkDrawWords * sizeof(glm::vec4);

    for (int frameIndex = 1; frameIndex <= 27; ++frameIndex) {
        const double displayTimeSeconds = static_cast<double>(frameIndex) * frameStepSeconds;
        ++cullingCache.frameCounter;
        cullingCache.displayTimeSeconds = displayTimeSeconds;
        resolveStreamChunkCullingBounds(streamGrid, radiusMeters, -10'000.0, 10'000.0, &planetary, &explorer,
                                        &cullingCache, nullptr, resolvedBounds);
        if (frameIndex == 1) {
            for (std::size_t chunkIndex = 0U; chunkIndex < resolvedBounds.size(); ++chunkIndex) {
                const auto& currentBound = resolvedBounds[chunkIndex];
                const auto& coldBound = coldBounds[chunkIndex];
                cullingUnionActivatedOnArrival = cullingUnionActivatedOnArrival || currentBound.hasActiveElevationUnion;
                if (currentBound.minimumElevationMeters >
                        std::min(coldBound.minimumElevationMeters, currentBound.targetMinimumElevationMeters) +
                            1.0e-6 ||
                    currentBound.maximumElevationMeters <
                        std::max(coldBound.maximumElevationMeters, currentBound.targetMaximumElevationMeters) -
                            1.0e-6) {
                    cullingUnionCoversOldAndTarget = false;
                }
            }
        }

        morphCache.beginFrame(displayTimeSeconds);
        anyTransitionUpdated = false;
        morphCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                       remeshedCount, &anyTransitionUpdated);
        const bool uploadedThisFrame = remeshedCount > 0U || anyTransitionUpdated;
        if (uploadedThisFrame) {
            ++uploadFrameCount;
            totalUploadedBytes += staticGridBytesPerUpload;
        }
        if (frameIndex == 1) {
            transitionActiveOnArrival = morphCache.activeTransitionCount() > 0U;
        }
        if (frameIndex >= 24) {
            if (uploadedThisFrame) {
                ++postCompletionUploadCount;
            }
            transitionClearedAfterDuration = morphCache.activeTransitionCount() == 0U;
            bool anyUnionStillActive = false;
            for (const auto& bound : resolvedBounds) {
                anyUnionStillActive = anyUnionStillActive || bound.hasActiveElevationUnion;
            }
            cullingUnionExpiredCleanly = !anyUnionStillActive;
        }

        const auto seamMetrics = measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint,
                                                                       static_cast<float>(radiusMeters));
        morphMaximumSeamMeters = std::max(morphMaximumSeamMeters, seamMetrics.maximumElevationDifferenceMeters);
        morphMaximumNormalDifferenceDegrees =
            std::max(morphMaximumNormalDifferenceDegrees, seamMetrics.maximumNormalAngleDifferenceDegrees);

        const std::vector<float> currentElevations = captureElevations(resolvedEntries);
        const double frameJumpPixels = measureMaximumVisiblePixelJump(previousElevations, currentElevations);
        if (frameIndex == 1) {
            arrivalFrameJumpPixels = frameJumpPixels;
        }
        morphMaximumSingleFrameJumpPixels = std::max(morphMaximumSingleFrameJumpPixels, frameJumpPixels);
        previousElevations = currentElevations;
    }

    double finalAuthoritativeErrorMeters = 0.0;
    for (std::size_t index = 0U; index < previousElevations.size(); ++index) {
        finalAuthoritativeErrorMeters =
            std::max(finalAuthoritativeErrorMeters,
                     static_cast<double>(std::abs(previousElevations[index] - authoritativeTargetElevations[index])));
    }

    // 3. Staggered mid-morph partial arrival: Stage A warm, west Stage B warms at frame 1, east Stage B warms at
    // frame 6.
    planetary.regionalCascadeCache->clear();
    warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, allGridDirections, {}, nullptr);
    SurfaceChunkGeometryCache staggeredCache;
    staggeredCache.beginFrame(0.0);
    staggeredCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                       remeshedCount, &anyTransitionUpdated);
    std::vector<float> staggeredPrevious = captureElevations(resolvedEntries);
    double staggeredMaximumSeamMeters = 0.0;
    double staggeredMaximumNormalDifferenceDegrees = 0.0;
    double staggeredMaximumSingleFrameJumpPixels = 0.0;
    for (int frameIndex = 1; frameIndex <= 33; ++frameIndex) {
        if (frameIndex == 1) {
            warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, {}, westDirections, nullptr);
        } else if (frameIndex == 6) {
            warmRegionalCascadeDirections(*planetary.regionalCascadeCache, sourceView, {}, eastDirections, nullptr);
        }
        staggeredCache.beginFrame(static_cast<double>(frameIndex) * frameStepSeconds);
        staggeredCache.resolveStaticChunks(chunkGrid, explorer, radiusMeters, &fixture.relief, nullptr, resolvedEntries,
                                           remeshedCount, &anyTransitionUpdated);
        const auto seamMetrics = measureEqualSizeChunkBorderContinuity(resolvedEntries, cameraSurfacePoint,
                                                                       static_cast<float>(radiusMeters));
        staggeredMaximumSeamMeters = std::max(staggeredMaximumSeamMeters, seamMetrics.maximumElevationDifferenceMeters);
        staggeredMaximumNormalDifferenceDegrees =
            std::max(staggeredMaximumNormalDifferenceDegrees, seamMetrics.maximumNormalAngleDifferenceDegrees);
        const std::vector<float> staggeredCurrent = captureElevations(resolvedEntries);
        staggeredMaximumSingleFrameJumpPixels = std::max(
            staggeredMaximumSingleFrameJumpPixels, measureMaximumVisiblePixelJump(staggeredPrevious, staggeredCurrent));
        staggeredPrevious = staggeredCurrent;
    }
    double staggeredFinalErrorMeters = 0.0;
    for (std::size_t index = 0U; index < staggeredPrevious.size(); ++index) {
        staggeredFinalErrorMeters =
            std::max(staggeredFinalErrorMeters,
                     static_cast<double>(std::abs(staggeredPrevious[index] - authoritativeTargetElevations[index])));
    }

    const bool passed = baselineInstantJumpPixels > 15.0 && arrivalFrameJumpPixels <= 1.0e-4 &&
                        morphMaximumSingleFrameJumpPixels <= 2.5 && morphMaximumSeamMeters <= 0.001 &&
                        morphMaximumNormalDifferenceDegrees <= 0.01 && finalAuthoritativeErrorMeters <= 1.0e-5 &&
                        transitionActiveOnArrival && transitionClearedAfterDuration &&
                        postCompletionUploadCount == 0U && cullingUnionActivatedOnArrival &&
                        cullingUnionCoversOldAndTarget && cullingUnionExpiredCleanly &&
                        staggeredMaximumSeamMeters <= 0.001 && staggeredMaximumNormalDifferenceDegrees <= 0.01 &&
                        staggeredMaximumSingleFrameJumpPixels <= 2.5 && staggeredFinalErrorMeters <= 1.0e-5 &&
                        staggeredCache.activeTransitionCount() == 0U;

    std::printf("  [temporal-morph] instantJump=%.2f px -> morphedMaxStep=%.2f px (arrival=%.4f px) | "
                "maxSeam=%.6f m (normal=%.4f deg) | finalErr=%.6f m | uploads=%zu frames (%.2f MB, postExpiry=%zu) | "
                "cullingUnion(active=%d covers=%d expired=%d) | staggered(seam=%.6f m normal=%.4f deg maxStep=%.2f px "
                "finalErr=%.6f m)\n",
                baselineInstantJumpPixels, morphMaximumSingleFrameJumpPixels, arrivalFrameJumpPixels,
                morphMaximumSeamMeters, morphMaximumNormalDifferenceDegrees, finalAuthoritativeErrorMeters,
                uploadFrameCount, static_cast<double>(totalUploadedBytes) / (1024.0 * 1024.0),
                postCompletionUploadCount, cullingUnionActivatedOnArrival ? 1 : 0,
                cullingUnionCoversOldAndTarget ? 1 : 0, cullingUnionExpiredCleanly ? 1 : 0, staggeredMaximumSeamMeters,
                staggeredMaximumNormalDifferenceDegrees, staggeredMaximumSingleFrameJumpPixels,
                staggeredFinalErrorMeters);
    if (!passed) {
        std::fprintf(stderr, "[temporal-morph] FAILED lockstep temporal transition verification.\n");
    }
    return passed;
}

// Verifies Phase 4G-4f crisp 0.25 m sub-voxel wet/dry shoreline temperature & albedo separation in
// evaluateDynamicFlowCell: dry rock 0.5 m inland past a 2.0 m shoreline stays cold (< 360 K, zero orange glow bleed!)
// for both shallow (0.8 m) and deep (16.0 m) liquid pools, while wet pool points stay incandescent (> 1,450 K) and
// uniform 4-wet / 4-dry cells stay bit-exact with standard bilinear interpolation.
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

    // 1. Mixed 2.0 m shoreline cell: West wet (1500 K, 0.8 m) vs East dry (320 K, 0.0 m).
    const auto shallowShore = makeFlowGrid({0.8f, 0.0f, 0.8f, 0.0f}, {1'500.0f, 320.0f, 1'500.0f, 320.0f},
                                           {wetAlbedo, dryAlbedo, wetAlbedo, dryAlbedo});
    const auto shallowWetInterior = probeCell(shallowShore, 0.25f, 0.5f);
    const auto shallowDryInlandHalfMeter = probeCell(shallowShore, 0.75f, 0.5f);
    const auto shallowWetEdge = probeCell(shallowShore, 0.0f, 0.5f);
    const auto shallowDryEdge = probeCell(shallowShore, 1.0f, 0.5f);

    // 2. Deep ocean shore (1500 K, 16.0 m vs 320 K, 0.0 m): deep liquid must NOT smear orange 1.9 m inland!
    const auto deepShore = makeFlowGrid({16.0f, 0.0f, 16.0f, 0.0f}, {1'500.0f, 320.0f, 1'500.0f, 320.0f},
                                        {wetAlbedo, dryAlbedo, wetAlbedo, dryAlbedo});
    const auto deepWetInterior = probeCell(deepShore, 0.25f, 0.5f);
    const auto deepDryInlandHalfMeter = probeCell(deepShore, 0.75f, 0.5f);

    // 3. Uniform 4-wet & 4-dry cells remain bit-exact with standard bilinear interpolation.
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

[[nodiscard]] bool verifyLiveBolideSelectiveChunkInvalidation(HighReliefCascadeFixture& fixture) {
    SurfaceExplorer explorer = placeSurfaceExplorer(fixture.siteDirection);
    alignTerrainChart(explorer, fixture.radiusMeters);

    // Near chunk around impact origin (0, 0) plus a far chunk 400 m away outside the ~15 m crater footprint.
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

    // Excavate a live bolide crater right at explorer.up (chart origin (0, 0)).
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

    // Next unchanged frame must hit warm cache with 0 remeshes.
    cache.beginFrame();
    cache.resolveStaticChunks(chunks, explorer, fixture.radiusMeters, relief.get(), nullptr, resolved, remeshedCount);
    const std::size_t steadyRemeshed = remeshedCount;

    // Thermal cooling bucket tick must remesh ONLY the 1 overlapping incandescent crater chunk (not the 400 m far
    // chunk).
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

    // 5. Run the 4G-5c/4G-5d flight/LOD continuity, standing-stream LRU footprint, lockstep temporal morph,
    //    4G-4f crisp dynamic-flow shoreline, and live bolide selective invalidation probes.
    HighReliefCascadeFixture highReliefFixture = buildHighReliefCascadeFixture();
    return verifyAsyncPartialLoadSeamContinuity(highReliefFixture) &&
           verifyChartRebaseContinuityAndGhostBorderNormals(highReliefFixture) &&
           verifyStandingSurfaceCascadeWorkingSetAndCutoffContinuity(highReliefFixture) &&
           verifyLockstepTemporalHeightfieldTransition(highReliefFixture) && verifyDynamicFlowCellCrispShoreline() &&
           verifyLiveBolideSelectiveChunkInvalidation(highReliefFixture);
}

} // namespace derivean::application::test
