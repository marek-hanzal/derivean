// Cohesive surface-clutter CPU unit-test suite (779 lines): keeps atlas geometry, determinism/cache thread-safety,
// physical suppression, basal grounding, live bolide overlay re-grounding, and Jolt boulder collision fixtures
// together.
#include "surface-clutter/SurfaceClutterTests.hpp"

#include "crustal-impacts/fn/EvaluateObliqueCraterGeometry.hpp"
#include "surface-bolides/schema/LiveBolideCraterLedger.hpp"
#include "surface-clutter/constant/SurfaceClutterConstants.hpp"
#include "surface-clutter/fn/BuildSurfaceClutterArchetypeAtlas.hpp"
#include "surface-clutter/fn/ComputeSurfaceClutterRevision.hpp"
#include "surface-clutter/fn/GenerateSurfaceClutterTile.hpp"
#include "surface-clutter/service/SurfaceClutterTileCache.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/gtc/quaternion.hpp>
#include <memory>
#include <numbers>
#include <thread>
#include <utility>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceClutter;
using namespace derivean::engine::surfaceExplorer;

constexpr double clutterTestEarthRadiusMeters = 6'371'000.0;

struct ClutterTestPlanetConfiguration {
    double elevationMeters = 650.0;
    float surfaceTemperatureKelvin = 282.0f;
    float liquidMassFraction = 0.0f;
    float brittleDamage = 0.0f;
    float macroSlope = 0.05f;
    float glacialErosionDepthMeters = 0.0f;
    float snowIceFraction = 0.0f;
    float glacierFraction = 0.0f;
    float sandAccumulation = 0.0f;
    float deflationLag = 0.0f;
    float soilThicknessMeters = 0.0f;
    float vegetationBiomass = 0.0f;
    float budykoAridity = 1.6f;
    float precipitationMetersPerSecond = 2.0e-8f;
    bool hasWater = false;
    float waterDepthMeters = 0.0f;
    double waterSurfaceElevationMeters = 0.0;
};

[[nodiscard]] std::shared_ptr<PlanetarySurfaceRelief> buildClutterTestPlanet(
    const ClutterTestPlanetConfiguration& configuration) {
    auto grid = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(1U, clutterTestEarthRadiusMeters, 0U);
    auto planetary = std::make_shared<PlanetarySurfaceRelief>();
    planetary->grid = std::make_shared<const world::voronoiSphere::VoronoiSphereGrid>(std::move(grid));
    const std::size_t cellCount = planetary->grid->totalCellCount;
    const auto assignScalarField = [cellCount](std::vector<float>& target, float value) {
        target.assign(cellCount, value);
    };
    planetary->referenceRadiusMeters = clutterTestEarthRadiusMeters;
    planetary->characteristicCellSpacingMeters = 1.0e6;
    planetary->planetSeed = 918273645ULL;
    planetary->sourceRunIdentity = 1U;
    planetary->sourceMatterRevision = 1U;
    planetary->interpolateDelaunay = true;
    planetary->hasPlasticDamage = configuration.brittleDamage > 0.0f;
    planetary->cellElevationsMeters.assign(cellCount, configuration.elevationMeters);
    planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(configuration.elevationMeters));
    planetary->cellMatteAlbedoRgb.assign(cellCount, glm::vec3{0.30f, 0.28f, 0.26f});
    assignScalarField(planetary->cellSurfaceTemperaturesKelvin, configuration.surfaceTemperatureKelvin);
    assignScalarField(planetary->cellPlasticDamages, configuration.brittleDamage);
    assignScalarField(planetary->cellLiquidMassFractions, configuration.liquidMassFraction);

    auto& fields = planetary->processFields;
    fields.valid = true;
    fields.hasActiveMultiscaleLandforms = true;
    fields.hasAtmosphere = true;
    fields.hasSurfaceHydrosphere = true;
    fields.referenceBaseElevationMeters = 0.0;
    assignScalarField(fields.deformation.felsicSilicateFraction, 0.72f);
    assignScalarField(fields.deformation.crustalThicknessMeters, 38'000.0f);
    assignScalarField(fields.deformation.maximumIncidentEdgeDamage, configuration.brittleDamage);
    assignScalarField(fields.deformation.signedConvergencePerSecond, 0.0f);
    assignScalarField(fields.deformation.deviatoricShearRatePerSecond, 0.0f);
    assignScalarField(fields.deformation.principalStrikeEast, 1.0f);
    assignScalarField(fields.deformation.principalStrikeNorth, 0.0f);
    assignScalarField(fields.deformation.scarpPolarityCrossStrike, 0.0f);
    assignScalarField(fields.deformation.topographicGradientEast, configuration.macroSlope);
    assignScalarField(fields.deformation.topographicGradientNorth, 0.0f);
    assignScalarField(fields.cellSurfaceIronMassFraction, 0.0f);
    assignScalarField(fields.cellBasaltFreshness, 0.0f);
    assignScalarField(fields.cellCoarseSiliciclasticThicknessMeters, 0.0f);
    assignScalarField(fields.cellFineSiliciclasticThicknessMeters, 0.0f);
    assignScalarField(fields.cellCarbonateThicknessMeters, 0.0f);
    assignScalarField(fields.cellEvaporiteThicknessMeters, 0.0f);
    assignScalarField(fields.cellSedimentLithificationFraction, 0.80f);
    assignScalarField(fields.cellMaficVolcanicEdificeThicknessMeters, 0.0f);
    assignScalarField(fields.cellFelsicVolcanicEdificeThicknessMeters, 0.0f);
    assignScalarField(fields.cellGlacialErosionDepthMeters, configuration.glacialErosionDepthMeters);
    assignScalarField(fields.cellSoilThicknessMeters, configuration.soilThicknessMeters);
    assignScalarField(fields.cellVegetationBiomassKilogramsPerSquareMeter, configuration.vegetationBiomass);
    assignScalarField(fields.cellTopographicReliefSlope, configuration.macroSlope);
    assignScalarField(fields.cellTopographicLaplacianPerMeter, 0.0f);
    assignScalarField(fields.cellDrainageAreaRatio, 1.0f);
    assignScalarField(fields.drainage.grossPrecipitationMetersPerSecond, configuration.precipitationMetersPerSecond);
    assignScalarField(fields.drainage.budykoAridityIndex, configuration.budykoAridity);
    assignScalarField(fields.drainage.runoffDischargeCubicMetersPerSecond, 0.0f);
    assignScalarField(fields.drainage.closedBasinEvaporiteIndex, 0.0f);
    assignScalarField(fields.drainage.equilibriumSnowIceFraction, configuration.snowIceFraction);
    assignScalarField(fields.drainage.equilibriumGlacierFraction, configuration.glacierFraction);
    assignScalarField(fields.drainage.downhillFlowEast, 1.0f);
    assignScalarField(fields.drainage.downhillFlowNorth, 0.0f);
    assignScalarField(fields.aeolian.sandAccumulationPotential, configuration.sandAccumulation);
    assignScalarField(fields.aeolian.deflationLagPotential, configuration.deflationLag);
    assignScalarField(fields.aeolian.aerodynamicDragLengthMeters, 0.2f);
    assignScalarField(fields.surfaceWind.windSpeedTenMetersPerSecond, 4.0f);
    assignScalarField(fields.surfaceWind.windEastMetersPerSecond, 4.0f);
    assignScalarField(fields.surfaceWind.windNorthMetersPerSecond, 0.0f);

    if (configuration.hasWater) {
        planetary->hasAuthoritativeSurfaceWater = true;
        assignScalarField(planetary->hydrosphere.cellWaterDepthMeters, configuration.waterDepthMeters);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount,
                                                                      configuration.waterSurfaceElevationMeters);
        assignScalarField(planetary->hydrosphere.cellOceanSignificantWaveHeightMeters, 1.5f);
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);
    return planetary;
}

[[nodiscard]] SurfaceRelief makeClutterTestRelief(std::shared_ptr<const PlanetarySurfaceRelief> planetary,
                                                  std::uint64_t baseRevision = 1U) noexcept {
    SurfaceRelief relief{};
    relief.planetaryCells = std::move(planetary);
    relief.baseRevision = baseRevision;
    relief.revision = baseRevision;
    return relief;
}

[[nodiscard]] SurfaceExplorer makeClutterTestExplorer(glm::dvec3 surfaceUpDirection = {0.58, 0.50, 0.64}) noexcept {
    SurfaceExplorer explorer{};
    explorer.up = glm::normalize(surfaceUpDirection);
    glm::dvec3 eastAxis{};
    glm::dvec3 northAxis{};
    surfaceExplorer::detail::computeSphericalEastNorthAxes(explorer.up, eastAxis, northAxis);
    explorer.east = eastAxis;
    explorer.south = -northAxis;
    return explorer;
}

[[nodiscard]] bool areClutterTilesBitEqual(const SurfaceClutterTileData& left,
                                           const SurfaceClutterTileData& right) noexcept {
    if (left.instances.size() != right.instances.size() ||
        left.minimumElevationMeters != right.minimumElevationMeters ||
        left.maximumElevationMeters != right.maximumElevationMeters) {
        return false;
    }
    for (std::size_t index = 0U; index < left.instances.size(); ++index) {
        const auto& leftInstance = left.instances[index];
        const auto& rightInstance = right.instances[index];
        if (leftInstance.chartPositionMeters != rightInstance.chartPositionMeters ||
            leftInstance.orientationChart != rightInstance.orientationChart ||
            leftInstance.mineralAlbedoRgb != rightInstance.mineralAlbedoRgb ||
            leftInstance.uniformScaleMeters != rightInstance.uniformScaleMeters ||
            leftInstance.snowCoverFraction != rightInstance.snowCoverFraction ||
            leftInstance.wetnessFraction != rightInstance.wetnessFraction ||
            leftInstance.dustOrMossCollarFraction != rightInstance.dustOrMossCollarFraction ||
            leftInstance.surfaceTemperatureKelvin != rightInstance.surfaceTemperatureKelvin ||
            leftInstance.archetypeIndex != rightInstance.archetypeIndex ||
            leftInstance.detailLayerIndex != rightInstance.detailLayerIndex ||
            leftInstance.collarMaterialMode != rightInstance.collarMaterialMode) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] std::shared_ptr<LocalSurfaceFlowSnapshot> buildMinimalValidFlowSnapshot(
    const SurfaceExplorer& explorer, SurfaceFlowFluidKind fluidKind, std::uint64_t patchRevision,
    double peakSolidifiedThicknessMeters) {
    auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    snapshot->centerDirectionUnit = explorer.up;
    snapshot->eastAxisUnit = explorer.east;
    snapshot->southAxisUnit = explorer.south;
    snapshot->planetRadiusMeters = clutterTestEarthRadiusMeters;
    snapshot->gridSideCells = 4U;
    snapshot->cellSpacingMeters = 2.0;
    snapshot->halfExtentMeters = 12.0;
    snapshot->minimumNormalDot = std::cos((12.0 + 32.0) / clutterTestEarthRadiusMeters);
    snapshot->patchRevision = patchRevision;
    snapshot->fluidKind = fluidKind;
    snapshot->peakSolidifiedThicknessMeters = peakSolidifiedThicknessMeters;
    snapshot->hasActiveMobileFlow = true;
    const std::size_t cellCount = 16U;
    snapshot->surfaceElevationMeters.assign(cellCount, 900.0);
    snapshot->temperatureKelvin.assign(cellCount, fluidKind == SurfaceFlowFluidKind::Magma ? 1'400.0f : 285.0f);
    snapshot->matteAlbedoRgb.assign(cellCount, glm::vec3{0.05f, 0.05f, 0.05f});
    return snapshot;
}

[[nodiscard]] bool verifyArchetypeAtlasValidity() {
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const std::size_t vertexBytes = atlas.vertices.size() * sizeof(SurfaceClutterArchetypeVertex);
    const std::size_t indexBytes = atlas.indices.size() * sizeof(std::uint16_t);
    const std::size_t totalAtlasBytes = vertexBytes + indexBytes;

    if (atlas.vertices.empty() || atlas.indices.empty() || atlas.vertices.size() >= 6'500U ||
        atlas.indices.size() >= 26'000U || totalAtlasBytes >= 256U * 1024U || atlas.vertices.size() > 65'535U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: atlas budget exceeded vertices=%zu indices=%zu bytes=%zu\n",
                     atlas.vertices.size(), atlas.indices.size(), totalAtlasBytes);
        return false;
    }

    for (std::uint32_t archetypeIndex = 0U; archetypeIndex < surfaceClutterArchetypeCount; ++archetypeIndex) {
        for (std::uint32_t levelIndex = 0U; levelIndex < surfaceClutterLevelOfDetailCount; ++levelIndex) {
            const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[archetypeIndex][levelIndex];
            if (slice.indexCount < 9U || (slice.indexCount % 3U) != 0U ||
                slice.firstIndex + slice.indexCount > atlas.indices.size() ||
                !(slice.boundingRadiusUnit > 0.1f && std::isfinite(slice.boundingRadiusUnit)) ||
                !(slice.localHalfExtentsUnit.x > 0.05f && slice.localHalfExtentsUnit.y > 0.05f &&
                  slice.localHalfExtentsUnit.z > 0.05f)) {
                std::fprintf(stderr, "[FAIL] SurfaceClutterTests: invalid slice archetype=%u lod=%u indexCount=%u\n",
                             archetypeIndex, levelIndex, slice.indexCount);
                return false;
            }
            for (std::uint32_t indexOffset = 0U; indexOffset < slice.indexCount; ++indexOffset) {
                const std::uint32_t globalVertexIndex =
                    slice.baseVertex + static_cast<std::uint32_t>(atlas.indices[slice.firstIndex + indexOffset]);
                if (globalVertexIndex >= atlas.vertices.size()) {
                    std::fprintf(stderr, "[FAIL] SurfaceClutterTests: out-of-range vertex index %u >= %zu\n",
                                 globalVertexIndex, atlas.vertices.size());
                    return false;
                }
            }
        }
    }

    for (const SurfaceClutterArchetypeVertex& vertex : atlas.vertices) {
        const float normalLength = glm::length(vertex.localNormal);
        if (!std::isfinite(vertex.localPosition.x) || !std::isfinite(vertex.localPosition.y) ||
            !std::isfinite(vertex.localPosition.z) || !std::isfinite(normalLength) ||
            std::abs(normalLength - 1.0f) > 1.0e-3f || !std::isfinite(vertex.basalContactFactor) ||
            vertex.basalContactFactor < 0.0f || vertex.basalContactFactor > 1.0f) {
            std::fprintf(stderr, "[FAIL] SurfaceClutterTests: invalid atlas vertex normalLength=%.5f contact=%.4f\n",
                         normalLength, vertex.basalContactFactor);
            return false;
        }
    }

    std::printf("[surface-clutter] atlas PASS vertices=%zu indices=%zu totalBytes=%zu (%.1f KiB)\n",
                atlas.vertices.size(), atlas.indices.size(), totalAtlasBytes,
                static_cast<double>(totalAtlasBytes) / 1024.0);
    return true;
}

[[nodiscard]] bool verifyBitExactDeterminismAndCache(const SurfaceExplorer& explorer,
                                                     const SurfaceRelief& rockyRelief) {
    const SurfaceClutterTileKey nearKey{.tileIndexX = 2, .tileIndexZ = -1, .tier = surfaceClutterNearDetailTier};
    const SurfaceClutterTileKey macroKey{.tileIndexX = 1, .tileIndexZ = 0, .tier = surfaceClutterMacroBoulderTier};
    const SurfaceClutterTileData firstNear =
        generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, nearKey);
    const SurfaceClutterTileData secondNear =
        generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, nearKey);
    const SurfaceClutterTileData firstMacro =
        generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, macroKey);
    const SurfaceClutterTileData secondMacro =
        generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, macroKey);

    if (firstNear.empty() || firstMacro.empty() || !areClutterTilesBitEqual(firstNear, secondNear) ||
        !areClutterTilesBitEqual(firstMacro, secondMacro)) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: determinism failed near=%zu macro=%zu\n",
                     firstNear.instances.size(), firstMacro.instances.size());
        return false;
    }

    const std::uint64_t baseRevision = computeSurfaceClutterBaseRevision(rockyRelief);
    SurfaceRelief waterFlowRelief = rockyRelief;
    waterFlowRelief.localFlow = buildMinimalValidFlowSnapshot(explorer, SurfaceFlowFluidKind::Water, 11U, 0.0);
    SurfaceRelief magmaFlowRelief = rockyRelief;
    magmaFlowRelief.localFlow = buildMinimalValidFlowSnapshot(explorer, SurfaceFlowFluidKind::Magma, 11U, 0.0);
    SurfaceRelief sameLavaNextTickRelief = rockyRelief;
    sameLavaNextTickRelief.localFlow = buildMinimalValidFlowSnapshot(explorer, SurfaceFlowFluidKind::Magma, 12U, 0.0);
    SurfaceRelief solidifiedLavaRelief = rockyRelief;
    auto solidifiedFlow = buildMinimalValidFlowSnapshot(explorer, SurfaceFlowFluidKind::Magma, 13U, 0.25);
    solidifiedFlow->totalSolidifiedVolumeCubicMeters = 40.0;
    solidifiedLavaRelief.localFlow = solidifiedFlow;
    const SurfaceClutterTileKey overlappingKey{0, 0, surfaceClutterNearDetailTier};
    const SurfaceClutterTileKey distantKey{40, 40, surfaceClutterMacroBoulderTier};
    if (computeSurfaceClutterRevision(waterFlowRelief) != baseRevision ||
        computeSurfaceClutterRevision(magmaFlowRelief) == baseRevision ||
        computeSurfaceClutterRevision(sameLavaNextTickRelief) != computeSurfaceClutterRevision(magmaFlowRelief) ||
        computeSurfaceClutterRevision(solidifiedLavaRelief) == computeSurfaceClutterRevision(magmaFlowRelief) ||
        computeSurfaceClutterEffectiveTileRevision(magmaFlowRelief, explorer, clutterTestEarthRadiusMeters,
                                                   overlappingKey, baseRevision) == baseRevision ||
        computeSurfaceClutterEffectiveTileRevision(magmaFlowRelief, explorer, clutterTestEarthRadiusMeters, distantKey,
                                                   baseRevision) != baseRevision) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: localFlow coarse/spatial revision gating failed\n");
        return false;
    }

    SurfaceClutterTileCache cache{3U};
    core::WorkQueue workerQueue{2U};
    const std::array<SurfaceClutterTileKey, 4U> keys{{
        {0, 0, surfaceClutterNearDetailTier},
        {1, 0, surfaceClutterNearDetailTier},
        {2, 0, surfaceClutterNearDetailTier},
        {3, 0, surfaceClutterNearDetailTier},
    }};
    std::size_t remainingAfterFirst = 0U;
    const auto firstBatch = cache.requestVisibleTiles(explorer, rockyRelief, clutterTestEarthRadiusMeters, baseRevision,
                                                      keys, &workerQueue, 2U, &remainingAfterFirst);
    std::size_t remainingAfterSecond = 0U;
    const auto secondBatch = cache.requestVisibleTiles(explorer, rockyRelief, clutterTestEarthRadiusMeters,
                                                       baseRevision, keys, &workerQueue, 2U, &remainingAfterSecond);
    const bool cacheValid = remainingAfterFirst == 2U && remainingAfterSecond == 0U && !firstBatch.empty() &&
                            !secondBatch.empty() && cache.residentTileCount() == 3U &&
                            cache.containsTile(keys[3U], baseRevision) &&
                            !cache.containsTile(keys[3U], baseRevision + 1U);
    if (!cacheValid) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: cache verification failed remaining=%zu->%zu\n",
                     remainingAfterFirst, remainingAfterSecond);
        return false;
    }

    // Verify chart-frame rebase automatically invalidates stale resident tiles even with an identical revision.
    const SurfaceExplorer rebasedExplorer = makeClutterTestExplorer({-0.52, 0.62, 0.58});
    const auto rebasedTile = cache.acquireTileSynchronously(rebasedExplorer, rockyRelief, clutterTestEarthRadiusMeters,
                                                            SurfaceClutterTileKey{0, 0, 5U});
    if (rebasedTile == nullptr || cache.residentTileCount() != 1U || cache.containsTile(keys[3U], baseRevision) ||
        !cache.containsTile(SurfaceClutterTileKey{0, 0, surfaceClutterMacroBoulderTier}, baseRevision)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceClutterTests: chart-frame rebase invalidation or tier normalization failed\n");
        return false;
    }
    cache.invalidate();
    if (cache.residentTileCount() != 0U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: cache invalidate left resident tiles\n");
        return false;
    }

    // Verify concurrent multi-threaded synchronous and visible-tile cache requests stay race-free and bit-exact.
    const std::array<SurfaceClutterTileKey, 4U> concurrentKeys{{
        {0, 0, surfaceClutterNearDetailTier},
        {1, 0, surfaceClutterNearDetailTier},
        {0, 0, surfaceClutterMacroBoulderTier},
        {1, 0, surfaceClutterMacroBoulderTier},
    }};
    std::array<SurfaceClutterTileData, 4U> referenceTiles{};
    for (std::size_t index = 0U; index < concurrentKeys.size(); ++index) {
        referenceTiles[index] =
            generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, concurrentKeys[index]);
    }
    SurfaceClutterTileCache concurrentCache{16U};
    std::atomic<bool> allThreadsConsistent{true};
    std::vector<std::thread> workers;
    workers.reserve(4U);
    for (std::size_t threadIndex = 0U; threadIndex < 4U; ++threadIndex) {
        workers.emplace_back([&, threadIndex]() {
            for (std::size_t iteration = 0U; iteration < 6U; ++iteration) {
                const std::size_t keyIndex = (threadIndex + iteration) % concurrentKeys.size();
                const auto tile = concurrentCache.acquireTileSynchronously(
                    explorer, rockyRelief, clutterTestEarthRadiusMeters, concurrentKeys[keyIndex]);
                if (tile == nullptr || !areClutterTilesBitEqual(*tile, referenceTiles[keyIndex])) {
                    allThreadsConsistent.store(false, std::memory_order_relaxed);
                }
                const auto batch = concurrentCache.requestVisibleTiles(
                    explorer, rockyRelief, clutterTestEarthRadiusMeters, baseRevision, concurrentKeys, nullptr, 2U);
                if (batch.size() > concurrentKeys.size()) {
                    allThreadsConsistent.store(false, std::memory_order_relaxed);
                }
            }
        });
    }
    for (std::thread& worker : workers) {
        worker.join();
    }
    if (!allThreadsConsistent.load() || concurrentCache.residentTileCount() > concurrentCache.capacity()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: concurrent cache stress test failed\n");
        return false;
    }

    std::printf("[surface-clutter] determinism-cache PASS nearInstances=%zu macroInstances=%zu\n",
                firstNear.instances.size(), firstMacro.instances.size());
    return true;
}

[[nodiscard]] bool verifyPhysicalSuppression(const SurfaceExplorer& explorer) {
    const std::array<std::pair<const char*, ClutterTestPlanetConfiguration>, 5U> suppressedCases{{
        {"molten-lava", ClutterTestPlanetConfiguration{.elevationMeters = 100.0,
                                                       .surfaceTemperatureKelvin = 1'400.0f,
                                                       .liquidMassFraction = 0.70f,
                                                       .brittleDamage = 0.80f,
                                                       .macroSlope = 0.35f}},
        {"deep-ocean", ClutterTestPlanetConfiguration{.elevationMeters = -50.0,
                                                      .brittleDamage = 0.75f,
                                                      .macroSlope = 0.30f,
                                                      .hasWater = true,
                                                      .waterDepthMeters = 50.0f,
                                                      .waterSurfaceElevationMeters = 0.0}},
        {"sheer-cliff",
         ClutterTestPlanetConfiguration{.elevationMeters = 800.0, .brittleDamage = 0.85f, .macroSlope = 1.45f}},
        {"pure-glacier", ClutterTestPlanetConfiguration{.elevationMeters = 1'200.0,
                                                        .surfaceTemperatureKelvin = 242.0f,
                                                        .brittleDamage = 0.75f,
                                                        .macroSlope = 0.25f,
                                                        .snowIceFraction = 0.98f,
                                                        .glacierFraction = 0.92f}},
        {"sand-dunes", ClutterTestPlanetConfiguration{.elevationMeters = 100.0,
                                                      .surfaceTemperatureKelvin = 302.0f,
                                                      .brittleDamage = 0.0f,
                                                      .macroSlope = 0.02f,
                                                      .sandAccumulation = 0.95f,
                                                      .budykoAridity = 3.5f,
                                                      .precipitationMetersPerSecond = 2.0e-9f}},
    }};

    for (const auto& [label, configuration] : suppressedCases) {
        const SurfaceRelief relief = makeClutterTestRelief(buildClutterTestPlanet(configuration));
        for (const std::uint8_t tier : {surfaceClutterNearDetailTier, surfaceClutterMacroBoulderTier}) {
            const SurfaceClutterTileData tile =
                generateSurfaceClutterTile(explorer, relief, clutterTestEarthRadiusMeters, {0, 0, tier});
            if (!tile.empty()) {
                std::fprintf(stderr, "[FAIL] SurfaceClutterTests: suppressed case '%s' tier=%u spawned %zu instances\n",
                             label, static_cast<unsigned>(tier), tile.instances.size());
                return false;
            }
        }
    }
    const SurfaceRelief meadowRelief = makeClutterTestRelief(buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = 240.0,
        .surfaceTemperatureKelvin = 288.0f,
        .brittleDamage = 0.0f,
        .macroSlope = 0.04f,
        .soilThicknessMeters = 1.4f,
        .vegetationBiomass = 4.5f,
        .budykoAridity = 0.75f,
        .precipitationMetersPerSecond = 3.5e-8f,
    }));
    const SurfaceClutterTileData meadowNearTile = generateSurfaceClutterTile(
        explorer, meadowRelief, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterNearDetailTier});
    const SurfaceClutterTileData meadowMacroTile = generateSurfaceClutterTile(
        explorer, meadowRelief, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterMacroBoulderTier});
    const SurfaceRelief zeroSoilMeadowRelief =
        makeClutterTestRelief(buildClutterTestPlanet(ClutterTestPlanetConfiguration{
            .elevationMeters = 240.0,
            .surfaceTemperatureKelvin = 288.0f,
            .brittleDamage = 0.35f,
            .macroSlope = 0.08f,
            .soilThicknessMeters = 0.0f,
            .vegetationBiomass = 8.7f,
            .budykoAridity = 0.75f,
            .precipitationMetersPerSecond = 3.5e-8f,
        }));
    const SurfaceClutterTileData zeroSoilMeadowNearTile = generateSurfaceClutterTile(
        explorer, zeroSoilMeadowRelief, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterNearDetailTier});
    const SurfaceClutterTileData zeroSoilMeadowMacroTile = generateSurfaceClutterTile(
        explorer, zeroSoilMeadowRelief, clutterTestEarthRadiusMeters, {0, 0, surfaceClutterMacroBoulderTier});
    if (meadowNearTile.instances.size() > 10U || meadowMacroTile.instances.size() > 5U ||
        zeroSoilMeadowNearTile.instances.size() > 10U || zeroSoilMeadowMacroTile.instances.size() > 4U) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceClutterTests: lush meadow too cluttered near=%zu macro=%zu zeroSoilNear=%zu "
                     "zeroSoilMacro=%zu\n",
                     meadowNearTile.instances.size(), meadowMacroTile.instances.size(),
                     zeroSoilMeadowNearTile.instances.size(), zeroSoilMeadowMacroTile.instances.size());
        return false;
    }
    std::printf("[surface-clutter] suppression PASS (molten, deep-ocean, sheer-cliff, pure-glacier, sand-dunes = 0; "
                "meadow near=%zu macro=%zu zeroSoilNear=%zu zeroSoilMacro=%zu)\n",
                meadowNearTile.instances.size(), meadowMacroTile.instances.size(),
                zeroSoilMeadowNearTile.instances.size(), zeroSoilMeadowMacroTile.instances.size());
    return true;
}

[[nodiscard]] bool verifyGroundingInvariant(const SurfaceExplorer& explorer, const SurfaceRelief& rockyRelief) {
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const PlanetarySurfaceRelief& rockyPlanet = *rockyRelief.planetaryCells;
    std::size_t verifiedInstances = 0U;
    double maximumRootAboveThresholdMeters = -1.0e9;

    for (const std::uint8_t tier : {surfaceClutterNearDetailTier, surfaceClutterMacroBoulderTier}) {
        for (int tileIndexX = -1; tileIndexX <= 1; ++tileIndexX) {
            const SurfaceClutterTileData tile =
                generateSurfaceClutterTile(explorer, rockyRelief, clutterTestEarthRadiusMeters, {tileIndexX, 0, tier});
            std::uint32_t hint = invalidDelaunayTriangleHint;
            for (const SurfaceClutterInstance& instance : tile.instances) {
                const glm::dvec2 slope = glm::dvec2{instance.chartPositionMeters.x, instance.chartPositionMeters.z} /
                                         clutterTestEarthRadiusMeters;
                const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
                double sampledElevationMeters = 0.0;
                const auto sample = samplePlanetarySurfaceWithHint(rockyPlanet, direction, hint,
                                                                   &sampledElevationMeters, nullptr, nullptr, true);
                const double groundElevationMeters = sample.oceanSurfaceDecomposition.hasWater
                                                         ? sample.oceanSurfaceDecomposition.solidBedElevationMeters
                                                         : sampledElevationMeters;
                const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[instance.archetypeIndex][0U];
                const glm::vec3 rotatedUp = instance.orientationChart * glm::vec3{0.0f, 1.0f, 0.0f};
                const double halfHeightMeters = static_cast<double>(slice.localHalfExtentsUnit.y) *
                                                static_cast<double>(instance.uniformScaleMeters);
                const double buriedRootElevation =
                    instance.chartPositionMeters.y - static_cast<double>(rotatedUp.y) * halfHeightMeters;
                const double thresholdElevation =
                    groundElevationMeters - 0.15 * static_cast<double>(instance.uniformScaleMeters);
                maximumRootAboveThresholdMeters =
                    std::max(maximumRootAboveThresholdMeters, buriedRootElevation - thresholdElevation);
                if (buriedRootElevation > thresholdElevation) {
                    std::fprintf(stderr,
                                 "[FAIL] SurfaceClutterTests: floating instance archetype=%u scale=%.3f root=%.4f "
                                 "threshold=%.4f ground=%.4f\n",
                                 static_cast<unsigned>(instance.archetypeIndex), instance.uniformScaleMeters,
                                 buriedRootElevation, thresholdElevation, groundElevationMeters);
                    return false;
                }
                ++verifiedInstances;
            }
        }
    }
    if (verifiedInstances < 20U) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: too few rocky talus instances verified (%zu)\n",
                     verifiedInstances);
        return false;
    }
    std::printf("[surface-clutter] grounding PASS verified=%zu maxRootMargin=%.4f m\n", verifiedInstances,
                maximumRootAboveThresholdMeters);
    return true;
}

[[nodiscard]] bool verifyLiveBolideCraterOverlayRegrounding(const SurfaceExplorer& explorer,
                                                            const SurfaceRelief& rockyRelief) {
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const SurfaceClutterTileKey tileKey{.tileIndexX = 0, .tileIndexZ = 0, .tier = surfaceClutterNearDetailTier};
    SurfaceClutterTileCache cache{8U};
    const auto baselineTile =
        cache.acquireTileSynchronously(explorer, rockyRelief, clutterTestEarthRadiusMeters, tileKey);
    if (baselineTile == nullptr || baselineTile->empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: baseline tile empty for live bolide overlay check\n");
        return false;
    }

    const glm::dvec3 craterCenterDirection = glm::normalize(surfaceDirectionToWorld(
        explorer, {8.0 / clutterTestEarthRadiusMeters, 1.0, 8.0 / clutterTestEarthRadiusMeters}));
    const auto buildCraterLedger = [&](std::uint64_t ledgerRevision, float rimRadiusMeters,
                                       double peakTemperatureKelvin) {
        auto ledger = std::make_shared<surfaceBolides::LiveBolideCraterLedger>();
        ledger->ledgerRevision = ledgerRevision;
        ledger->currentTimestamp = surfaceBolides::ExactBolideTimestamp{100LL, 0.0};
        surfaceBolides::PersistentBolideCraterEdit edit{};
        edit.crater.centerDirectionX = static_cast<float>(craterCenterDirection.x);
        edit.crater.centerDirectionY = static_cast<float>(craterCenterDirection.y);
        edit.crater.centerDirectionZ = static_cast<float>(craterCenterDirection.z);
        edit.crater.rimRadiusMeters = rimRadiusMeters;
        edit.crater.excavationDepthMeters = 8.0f;
        edit.crater.rimHeightMeters = 1.5f;
        edit.crater.impactAngleRadians = static_cast<float>(0.5 * std::numbers::pi);
        edit.preparedGeometry = simulation::crustalImpacts::prepareObliqueCraterGeometry(edit.crater);
        edit.planetRadiusMeters = clutterTestEarthRadiusMeters;
        edit.surfaceGravityMetersPerSecondSquared = 9.81;
        edit.outerBoundingRadiusMeters = edit.preparedGeometry.outerBoundingRadiusMeters;
        edit.minimumNormalDot = -1.0;
        edit.peakShockFloorTemperatureKelvin = peakTemperatureKelvin;
        edit.ambientFloorTemperatureKelvin = 278.0;
        edit.radiativeCoolingRateCoefficient = 0.0;
        edit.impactTimestamp = surfaceBolides::ExactBolideTimestamp{0LL, 0.0};
        edit.excavationDurationSeconds = 1.0;
        edit.analyticalEjectaVolumeScale = 1.0;
        static_cast<void>(ledger->craters.append(edit));
        return ledger;
    };

    SurfaceRelief cooledCraterRelief = rockyRelief;
    cooledCraterRelief.liveBolideCraters = buildCraterLedger(1U, 26.0f, 320.0);
    if (computeSurfaceClutterRevision(cooledCraterRelief) == computeSurfaceClutterRevision(rockyRelief)) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: live bolide crater did not advance clutter revision\n");
        return false;
    }
    const auto craterTile =
        cache.acquireTileSynchronously(explorer, cooledCraterRelief, clutterTestEarthRadiusMeters, tileKey);
    if (craterTile == nullptr || craterTile->empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: cooled crater tile unexpectedly empty\n");
        return false;
    }

    std::uint32_t craterHint = invalidDelaunayTriangleHint;
    std::uint32_t planetaryHint = invalidDelaunayTriangleHint;
    double maximumDownwardRegroundShiftMeters = 0.0;
    for (const SurfaceClutterInstance& instance : craterTile->instances) {
        const glm::dvec2 slope =
            glm::dvec2{instance.chartPositionMeters.x, instance.chartPositionMeters.z} / clutterTestEarthRadiusMeters;
        const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(explorer, {slope.x, 1.0, slope.y}));
        double craterGroundMeters = 0.0;
        static_cast<void>(sampleSurfaceReliefWithHint(cooledCraterRelief, direction, craterHint, &craterGroundMeters,
                                                      nullptr, nullptr, true));
        double planetaryGroundMeters = 0.0;
        static_cast<void>(samplePlanetarySurfaceWithHint(*rockyRelief.planetaryCells, direction, planetaryHint,
                                                         &planetaryGroundMeters, nullptr, nullptr, true));
        const SurfaceClutterArchetypeLevelSlice& slice = atlas.slices[instance.archetypeIndex][0U];
        const glm::vec3 rotatedUp = instance.orientationChart * glm::vec3{0.0f, 1.0f, 0.0f};
        const double halfHeightMeters =
            static_cast<double>(slice.localHalfExtentsUnit.y) * static_cast<double>(instance.uniformScaleMeters);
        const double buriedRootElevation =
            instance.chartPositionMeters.y - static_cast<double>(rotatedUp.y) * halfHeightMeters;
        const double thresholdElevation = craterGroundMeters - 0.15 * static_cast<double>(instance.uniformScaleMeters);
        if (buriedRootElevation > thresholdElevation) {
            std::fprintf(stderr,
                         "[FAIL] SurfaceClutterTests: crater instance floating root=%.3f threshold=%.3f ground=%.3f\n",
                         buriedRootElevation, thresholdElevation, craterGroundMeters);
            return false;
        }
        maximumDownwardRegroundShiftMeters =
            std::max(maximumDownwardRegroundShiftMeters, planetaryGroundMeters - instance.chartPositionMeters.y);
    }
    if (maximumDownwardRegroundShiftMeters < 1.0) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceClutterTests: crater instances did not re-ground into excavation (%.3f m)\n",
                     maximumDownwardRegroundShiftMeters);
        return false;
    }

    SurfaceRelief moltenCraterRelief = rockyRelief;
    moltenCraterRelief.liveBolideCraters = buildCraterLedger(2U, 42.0f, 1'900.0);
    const auto moltenTile =
        cache.acquireTileSynchronously(explorer, moltenCraterRelief, clutterTestEarthRadiusMeters, tileKey);
    if (moltenTile == nullptr || !moltenTile->empty()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: incandescent bolide crater floor did not suppress clutter\n");
        return false;
    }

    std::printf("[surface-clutter] live-bolide-reground PASS cooledInstances=%zu maxDrop=%.2f m moltenInstances=0\n",
                craterTile->instances.size(), maximumDownwardRegroundShiftMeters);
    return true;
}

[[nodiscard]] bool verifyJoltBoulderCollision(const SurfaceExplorer& baseExplorer,
                                              const std::shared_ptr<PlanetarySurfaceRelief>& rockyPlanet) {
    SurfaceExplorer explorer = baseExplorer;
    explorer.flying = false;
    explorer.grounded = true;
    explorer.altitudeMeters = 0.0;

    const SurfaceRelief relief = makeClutterTestRelief(rockyPlanet, 1U);
    const SurfaceClutterTileData macroTile = generateSurfaceClutterTile(explorer, relief, clutterTestEarthRadiusMeters,
                                                                        {0, 0, surfaceClutterMacroBoulderTier});
    const SurfaceClutterInstance* targetBoulder = nullptr;
    for (const SurfaceClutterInstance& candidate : macroTile.instances) {
        if (static_cast<double>(candidate.uniformScaleMeters) < surfaceClutterCollisionMinimumRadiusMeters + 0.15) {
            continue;
        }
        bool approachBlocked = false;
        for (const SurfaceClutterInstance& other : macroTile.instances) {
            if (&other == &candidate ||
                static_cast<double>(other.uniformScaleMeters) < surfaceClutterCollisionMinimumRadiusMeters) {
                continue;
            }
            const double deltaX = candidate.chartPositionMeters.x - other.chartPositionMeters.x;
            const double deltaZ = std::abs(candidate.chartPositionMeters.z - other.chartPositionMeters.z);
            if (deltaX > 0.1 && deltaX < 3.8 && deltaZ < 2.0) {
                approachBlocked = true;
                break;
            }
        }
        if (!approachBlocked) {
            targetBoulder = &candidate;
            break;
        }
        if (targetBoulder == nullptr) {
            targetBoulder = &candidate;
        }
    }
    if (targetBoulder == nullptr) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: no collidable macro boulder found on rocky talus tile\n");
        return false;
    }

    const double startX = targetBoulder->chartPositionMeters.x - 3.2;
    const double startZ = targetBoulder->chartPositionMeters.z;
    std::uint32_t hint = invalidDelaunayTriangleHint;
    const glm::dvec3 startDirection = glm::normalize(surfaceDirectionToWorld(
        explorer, {startX / clutterTestEarthRadiusMeters, 1.0, startZ / clutterTestEarthRadiusMeters}));
    double startGroundElevation = 0.0;
    static_cast<void>(samplePlanetarySurfaceWithHint(*rockyPlanet, startDirection, hint, &startGroundElevation, nullptr,
                                                     nullptr, true));

    SurfacePlayerCollision collision{};
    const SurfaceClutterArchetypeAtlas& atlas = acquireSharedSurfaceClutterArchetypeAtlas();
    const SurfaceClutterArchetypeLevelSlice& boulderSlice = atlas.slices[targetBoulder->archetypeIndex][0U];
    const glm::vec3 boulderBoxHalfExtents =
        glm::max(0.85f * boulderSlice.localHalfExtentsUnit * targetBoulder->uniformScaleMeters, glm::vec3{0.10f});
    const glm::quat inverseBoulderOrientation = glm::inverse(glm::normalize(targetBoulder->orientationChart));
    glm::dvec3 feet{startX, startGroundElevation + 0.05, startZ};
    double verticalSpeed = 0.0;
    double minimumSignedClearanceMeters = 1.0e6;
    for (int stepIndex = 0; stepIndex < 90; ++stepIndex) {
        const auto moved = collision.move(explorer, &relief, clutterTestEarthRadiusMeters, feet, {3.8, 0.0, 0.0}, 0.0,
                                          verticalSpeed, false, 9.81, 0.02);
        if (!std::isfinite(moved.feetMeters.x) || !std::isfinite(moved.feetMeters.y) ||
            !std::isfinite(moved.feetMeters.z) || !std::isfinite(moved.verticalMetersPerSecond)) {
            std::fprintf(stderr, "[FAIL] SurfaceClutterTests: non-finite player state during boulder collision\n");
            return false;
        }
        feet = moved.feetMeters;
        verticalSpeed = moved.verticalMetersPerSecond;
        explorer.grounded = moved.onGround;

        const glm::vec3 torsoOffsetChart =
            glm::vec3(feet + glm::dvec3{0.0, 0.85, 0.0} - targetBoulder->chartPositionMeters);
        const glm::vec3 localTorso = inverseBoulderOrientation * torsoOffsetChart;
        const glm::vec3 excess = glm::abs(localTorso) - boulderBoxHalfExtents;
        const double signedBoxDistance = static_cast<double>(glm::length(glm::max(excess, glm::vec3{0.0f})) +
                                                             std::min(std::max({excess.x, excess.y, excess.z}), 0.0f));
        minimumSignedClearanceMeters = std::min(minimumSignedClearanceMeters, signedBoxDistance);
    }

    if (!collision.hasActiveSurfaceClutterCollision() || minimumSignedClearanceMeters < -0.05 ||
        minimumSignedClearanceMeters >= 0.50) {
        std::fprintf(
            stderr, "[FAIL] SurfaceClutterTests: Jolt surface-clutter collision failed active=%d minClearance=%.3f m\n",
            collision.hasActiveSurfaceClutterCollision() ? 1 : 0, minimumSignedClearanceMeters);
        return false;
    }

    // Confirm deep-ocean planets deactivate Jolt clutter collision cleanly.
    const SurfaceRelief oceanRelief = makeClutterTestRelief(buildClutterTestPlanet(ClutterTestPlanetConfiguration{
                                                                .elevationMeters = -50.0,
                                                                .hasWater = true,
                                                                .waterDepthMeters = 50.0f,
                                                                .waterSurfaceElevationMeters = 0.0,
                                                            }),
                                                            2U);
    collision.invalidateTerrain();
    static_cast<void>(collision.move(explorer, &oceanRelief, clutterTestEarthRadiusMeters, {2.0, 0.5, 2.0},
                                     {0.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.016));
    if (collision.hasActiveSurfaceClutterCollision()) {
        std::fprintf(stderr, "[FAIL] SurfaceClutterTests: deep-ocean planet kept clutter collision active\n");
        return false;
    }

    std::printf("[surface-clutter] jolt-collision PASS activeOnTalus=1 inactiveOnOcean=1 targetScale=%.2f m "
                "minClearance=%.3f m finalFeet=(%.2f, %.2f, %.2f)\n",
                targetBoulder->uniformScaleMeters, minimumSignedClearanceMeters, feet.x, feet.y, feet.z);
    return true;
}

} // namespace

bool checkSurfaceClutter() {
    const SurfaceExplorer explorer = makeClutterTestExplorer();
    const auto rockyTalusPlanet = buildClutterTestPlanet(ClutterTestPlanetConfiguration{
        .elevationMeters = 900.0,
        .surfaceTemperatureKelvin = 278.0f,
        .brittleDamage = 0.72f,
        .macroSlope = 0.36f,
        .glacialErosionDepthMeters = 18.0f,
        .deflationLag = 0.45f,
        .budykoAridity = 1.8f,
    });
    const SurfaceRelief rockyRelief = makeClutterTestRelief(rockyTalusPlanet, 1U);

    return verifyArchetypeAtlasValidity() && verifyBitExactDeterminismAndCache(explorer, rockyRelief) &&
           verifyPhysicalSuppression(explorer) && verifyGroundingInvariant(explorer, rockyRelief) &&
           verifyLiveBolideCraterOverlayRegrounding(explorer, rockyRelief) &&
           verifyJoltBoulderCollision(explorer, rockyTalusPlanet);
}

} // namespace derivean::engine::test
