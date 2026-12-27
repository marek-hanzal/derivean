// Cohesive regression checks for Scale C Water SWE brick-grid parity, brick-seam halo gradients, selective cache
// eviction, live-relief sea-ice eligibility, coastal Magma water collision/3D masking, bilinear coastal anchor
// interpolation, still-water abyssal floor anchoring, and hot sea-ice rim optics (481 lines).
#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/fn/RefreshVolumetricTerrainCollisionBody.hpp"
#include "surface-player-collision/fn/RefreshVolumetricWaterSurfaceCollisionBody.hpp"
#include "surface-player-collision/schema/VolumetricWaterSurfaceCollisionState.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/InternalVolumetricLiveOverlays.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"
#include "surface-volumetric-terrain/fn/VolumetricTerrainEligibility.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainCacheRevision.hpp"
#include "surface-volumetric-terrain/service/VolumetricTerrainBrickCache.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test::volumetricSweParity {

[[nodiscard]] inline std::shared_ptr<surfaceExplorer::LocalSurfaceFlowSnapshot> makeTestSurfaceFlowPatch(
    const surfaceExplorer::SurfaceExplorer& explorer, glm::dvec3 centerDirectionUnit,
    surfaceExplorer::SurfaceFlowFluidKind fluidKind, double surfaceElevationMeters, float mobileDepthMeters,
    float temperatureKelvin, std::uint64_t patchRevision, bool initiallyWater) {
    using namespace surfaceExplorer;
    auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
    snapshot->fluidKind = fluidKind;
    const glm::dvec3 unitCenter = glm::normalize(centerDirectionUnit);
    const glm::dvec3 tangentEast = glm::normalize(explorer.east - glm::dot(explorer.east, unitCenter) * unitCenter);
    const glm::dvec3 tangentSouth = glm::normalize(explorer.south - glm::dot(explorer.south, unitCenter) * unitCenter -
                                                   glm::dot(explorer.south, tangentEast) * tangentEast);
    snapshot->centerDirectionUnit = unitCenter;
    snapshot->eastAxisUnit = tangentEast;
    snapshot->southAxisUnit = tangentSouth;
    snapshot->planetRadiusMeters = volumetricFixtures::testEarthRadiusMeters;
    snapshot->halfExtentMeters = 24.0;
    snapshot->cellSpacingMeters = 2.0;
    snapshot->edgeBlendMarginMeters = 2.0;
    snapshot->minimumNormalDot = std::cos(48.0 / volumetricFixtures::testEarthRadiusMeters);
    snapshot->gridSideCells = 24U;
    snapshot->patchRevision = patchRevision;
    snapshot->hasActiveMobileFlow = true;
    snapshot->carriesObstacleAwareWaves = (fluidKind == SurfaceFlowFluidKind::Water);
    snapshot->maximumElevationMeters = surfaceElevationMeters;
    constexpr std::size_t snapshotCellCount = 24U * 24U;
    snapshot->surfaceElevationMeters.assign(snapshotCellCount, surfaceElevationMeters);
    snapshot->temperatureKelvin.assign(snapshotCellCount, temperatureKelvin);
    snapshot->bulkTemperatureKelvin.assign(snapshotCellCount, temperatureKelvin);
    snapshot->liquidMassFraction.assign(snapshotCellCount, 1.0f);
    snapshot->mobileDepthMeters.assign(snapshotCellCount, mobileDepthMeters);
    snapshot->accretedBedThicknessMeters.assign(snapshotCellCount, 0.0f);
    snapshot->matteAlbedoRgb.assign(snapshotCellCount, fluidKind == SurfaceFlowFluidKind::Water
                                                           ? glm::vec3{0.02f, 0.05f, 0.09f}
                                                           : glm::vec3{0.06f, 0.05f, 0.04f});
    snapshot->initialWaterMask.assign(snapshotCellCount, initiallyWater ? 1U : 0U);
    snapshot->waveExposureFraction.assign(snapshotCellCount, 0.0f);
    snapshot->breakingFoamFraction.assign(snapshotCellCount, 0.0f);
    return snapshot;
}

[[nodiscard]] inline bool verifyVolumetricWaterBrickGridSeamAndEligibility() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace submergedOverlayParity;
    using namespace volumetricFixtures;

    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto directionAtChart = [&](glm::dvec2 chartMeters) noexcept -> glm::dvec3 {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
    };

    const auto coastalSeaIcePlanet = buildSyntheticWaterBasinPlanet(explorer, -1.5, 252.0f, 0.99f, 1.2f);
    const auto deepSeaIcePlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 252.0f, 0.99f, 2.4f);
    const auto temperateOceanPlanet = buildSyntheticWaterBasinPlanet(explorer, -12.0, 288.0f, 0.0f, 0.0f);

    std::uint32_t hint = invalidDelaunayTriangleHint;
    glm::dvec2 floeChartMeters{0.0, 0.0};
    for (int probeStep = 0; probeStep < 32; ++probeStep) {
        floeChartMeters = {static_cast<double>(probeStep) * 4.0, 0.0};
        if (sampleVolumetricTerrainColumn(explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                          0.25, 1.0)
                .consolidatedSeaIce) {
            break;
        }
    }
    const glm::dvec3 floeDirection = directionAtChart(floeChartMeters);
    const std::int32_t brickOriginEast = static_cast<std::int32_t>(std::floor(floeChartMeters.x / 4.0)) * 4;

    const SurfaceRelief coastalBaseRelief{.planetaryCells = coastalSeaIcePlanet, .baseRevision = 1U, .revision = 1U};
    const auto baseCoastalColumn = sampleVolumetricTerrainColumn(
        explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, {static_cast<double>(brickOriginEast) + 2.0, 2.0}, hint,
        0.25, 1.0, nullptr, nullptr, &coastalBaseRelief, true);
    const double expectedDryBedMeters =
        baseCoastalColumn.waterSurfaceElevationMeters - baseCoastalColumn.waterDepthMeters;

    // 1a. Coastal Water SWE drawdown without any crater drops the 3D brick grid from floating sea ice to dry bed,
    //     invalidates only overlapping wet bricks (never dry inland bricks), and keeps temperate open-water ticks at 0.
    const auto drawdownFlow =
        makeTestSurfaceFlowPatch(explorer, floeDirection, SurfaceFlowFluidKind::Water, -2.0, 0.0f, 252.0f, 1U, true);
    const SurfaceRelief coastalDrawdownRelief{
        .planetaryCells = coastalSeaIcePlanet, .localFlow = drawdownFlow, .baseRevision = 1U, .revision = 2U};
    const VolumetricTerrainColumnGrid drawdownGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, brickOriginEast, 0, 4U, &coastalDrawdownRelief);
    const std::size_t interiorCenterSlot =
        static_cast<std::size_t>(volumetricBrickApronCells + 8U) * drawdownGrid.cornerCountPerSide +
        (volumetricBrickApronCells + 8U);
    const VolumetricTerrainColumnContext& drawdownCenter = drawdownGrid.cornerColumns[interiorCenterSlot];

    VolumetricTerrainBrickCache brickCache{64U};
    const VolumetricTerrainCacheRevision baseRevision = buildVolumetricTerrainCacheRevision(coastalBaseRelief, 1U);
    const VolumetricTerrainCacheRevision drawdownRevision =
        buildVolumetricTerrainCacheRevision(coastalDrawdownRelief, 1U);
    const VolumetricTerrainBrickKey coastalBrickKey{brickOriginEast, -4, 0, 4U, 0U};
    const VolumetricTerrainBrickKey dryDistantBrickKey{brickOriginEast + 240, 0, 0, 4U, 0U};
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *coastalSeaIcePlanet, testEarthRadiusMeters,
                                                           baseRevision, coastalBrickKey, &coastalBaseRelief));
    static_cast<void>(brickCache.acquireBrickSynchronously(explorer, *coastalSeaIcePlanet, testEarthRadiusMeters,
                                                           baseRevision, dryDistantBrickKey, &coastalBaseRelief));
    bool drawdownFullClear = false;
    static_cast<void>(brickCache.synchronizeRevision(explorer, testEarthRadiusMeters, drawdownRevision,
                                                     &coastalDrawdownRelief, &drawdownFullClear));
    const auto temperateWaveOne =
        makeTestSurfaceFlowPatch(explorer, floeDirection, SurfaceFlowFluidKind::Water, 0.25, 12.25f, 288.0f, 1U, true);
    const auto temperateWaveTwo =
        makeTestSurfaceFlowPatch(explorer, floeDirection, SurfaceFlowFluidKind::Water, 0.45, 12.45f, 288.0f, 2U, true);
    const SurfaceRelief temperateReliefOne{
        .planetaryCells = temperateOceanPlanet, .localFlow = temperateWaveOne, .baseRevision = 1U, .revision = 1U};
    const SurfaceRelief temperateReliefTwo{
        .planetaryCells = temperateOceanPlanet, .localFlow = temperateWaveTwo, .baseRevision = 1U, .revision = 2U};
    const bool drawdownGridAndCacheValid =
        drawdownGrid.valid && !drawdownCenter.hasWater && !drawdownCenter.consolidatedSeaIce &&
        std::abs(drawdownCenter.solidBedElevationMeters - expectedDryBedMeters) < 1.0e-3 &&
        glm::length(drawdownCenter.matteAlbedoRgb - baseCoastalColumn.dryBedAlbedoRgb) < 1.0e-4f &&
        drawdownRevision != baseRevision && drawdownRevision.localWaterFlowSolidStateSignature != 0U &&
        !drawdownFullClear && brickCache.findResidentBrick(coastalBrickKey) == nullptr &&
        brickCache.findResidentBrick(dryDistantBrickKey) != nullptr &&
        buildVolumetricTerrainCacheRevision(temperateReliefOne, 1U).localWaterFlowSolidStateSignature == 0U &&
        buildVolumetricTerrainCacheRevision(temperateReliefTwo, 1U).localWaterFlowSolidStateSignature == 0U;

    // 1b. Adjacent brick seam parity + halo gradient coherence when Brick A overlaps crater + Water SWE while
    //     adjacent Brick B overlaps only Water SWE (no crater), with drawdown step right at the shared seam.
    const glm::dvec3 seamPatchCenter = directionAtChart({static_cast<double>(brickOriginEast) + 1.0, 0.0});
    auto partialWaveFlow =
        makeTestSurfaceFlowPatch(explorer, seamPatchCenter, SurfaceFlowFluidKind::Water, 0.50, 80.5f, 252.0f, 3U, true);
    for (std::size_t row = 0U; row < 24U; ++row) {
        for (std::size_t column = 0U; column < 24U; ++column) {
            const double localEastMeters = -24.0 + (static_cast<double>(column) + 0.5) * 2.0;
            if (localEastMeters >= 2.5) {
                partialWaveFlow->surfaceElevationMeters[row * 24U + column] = -2.0;
                partialWaveFlow->mobileDepthMeters[row * 24U + column] = 0.0f;
            }
        }
    }
    const auto leftBrickCraterLedger = buildSyntheticLiveCraterLedger(
        directionAtChart({static_cast<double>(brickOriginEast) + 0.5, 2.0}), 1.0f, 0.10f, 0.04f, 252.0, 252.0, 1U);
    if (!leftBrickCraterLedger) {
        return false;
    }
    const SurfaceRelief seamRelief{.planetaryCells = coastalSeaIcePlanet,
                                   .localFlow = partialWaveFlow,
                                   .liveBolideCraters = leftBrickCraterLedger,
                                   .baseRevision = 1U,
                                   .revision = 3U};
    const VolumetricTerrainColumnGrid brickGridA = sampleVolumetricTerrainColumnGrid(
        explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, brickOriginEast, 0, 4U, &seamRelief);
    const VolumetricTerrainColumnGrid brickGridB = sampleVolumetricTerrainColumnGrid(
        explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, brickOriginEast + 4, 0, 4U, &seamRelief);
    bool adjacentBrickSeamMatch = brickGridA.valid && brickGridB.valid;
    double maximumSeamElevationDeltaMeters = 0.0;
    double maximumSeamGradientDelta = 0.0;
    bool observedNonZeroDrawdownGradient = false;
    const std::uint32_t cornerCount = brickGridA.cornerCountPerSide;
    for (std::uint32_t cornerZ = 0U; cornerZ < cornerCount && adjacentBrickSeamMatch; ++cornerZ) {
        const auto& eastFaceA =
            brickGridA.cornerColumns[static_cast<std::size_t>(cornerZ) * cornerCount + (cornerCount - 2U)];
        const auto& westFaceB = brickGridB.cornerColumns[static_cast<std::size_t>(cornerZ) * cornerCount + 1U];
        maximumSeamElevationDeltaMeters =
            std::max(maximumSeamElevationDeltaMeters,
                     std::abs(eastFaceA.solidBedElevationMeters - westFaceB.solidBedElevationMeters));
        maximumSeamGradientDelta =
            std::max({maximumSeamGradientDelta, std::abs(eastFaceA.macroGradientEast - westFaceB.macroGradientEast),
                      std::abs(eastFaceA.macroGradientSouth - westFaceB.macroGradientSouth)});
        observedNonZeroDrawdownGradient =
            observedNonZeroDrawdownGradient || std::abs(eastFaceA.macroGradientEast) > 0.05;
        if (eastFaceA.hasWater != westFaceB.hasWater || eastFaceA.consolidatedSeaIce != westFaceB.consolidatedSeaIce) {
            adjacentBrickSeamMatch = false;
        }
    }
    adjacentBrickSeamMatch = adjacentBrickSeamMatch && maximumSeamElevationDeltaMeters < 1.0e-9 &&
                             maximumSeamGradientDelta < 1.0e-9 && observedNonZeroDrawdownGradient;

    // 1c. Live-relief sea-ice eligibility agrees with drawdown and punching craters across collision & aim.
    const glm::dvec2 probeMinimum{floeChartMeters.x - 1.0, floeChartMeters.y - 1.0};
    const glm::dvec2 probeMaximum{floeChartMeters.x + 1.0, floeChartMeters.y + 1.0};
    const auto widePunchCrater = buildSyntheticLiveCraterLedger(floeDirection, 14.0f, 6.0f, 0.8f, 1900.0, 252.0, 2U);
    if (!widePunchCrater) {
        return false;
    }
    const SurfaceRelief punchedSeaIceRelief{
        .planetaryCells = deepSeaIcePlanet, .liveBolideCraters = widePunchCrater, .baseRevision = 1U, .revision = 4U};
    SurfaceExplorer walkExplorer = explorer;
    walkExplorer.flying = false;
    const bool eligibilityParityValid =
        footprintTouchesConsolidatedSeaIce(explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, probeMinimum,
                                           probeMaximum, 0.25, &coastalBaseRelief) &&
        !footprintTouchesConsolidatedSeaIce(explorer, *coastalSeaIcePlanet, testEarthRadiusMeters, probeMinimum,
                                            probeMaximum, 0.25, &coastalDrawdownRelief) &&
        !footprintTouchesConsolidatedSeaIce(explorer, *deepSeaIcePlanet, testEarthRadiusMeters, probeMinimum,
                                            probeMaximum, 0.25, &punchedSeaIceRelief) &&
        !shouldUseVolumetricTerrainCollision(walkExplorer, &coastalBaseRelief, testEarthRadiusMeters,
                                             {floeChartMeters.x, 0.25, floeChartMeters.y}) &&
        shouldUseVolumetricTerrainCollision(walkExplorer, &coastalDrawdownRelief, testEarthRadiusMeters,
                                            {floeChartMeters.x, -1.5, floeChartMeters.y});

    if (!drawdownGridAndCacheValid || !adjacentBrickSeamMatch || !eligibilityParityValid) {
        const std::size_t midRow = static_cast<std::size_t>(cornerCount / 2U) * cornerCount;
        const auto& westOfSeam = brickGridA.cornerColumns[midRow + (cornerCount - 3U)];
        const auto& onSeamA = brickGridA.cornerColumns[midRow + (cornerCount - 2U)];
        const auto& eastOfSeam = brickGridA.cornerColumns[midRow + (cornerCount - 1U)];
        std::fprintf(stderr,
                     "[FAIL] VolumetricSweParity(Water): gridCache=%d seam=%d(elev=%.2e grad=%.2e nonZero=%d "
                     "y=(%.3f,%.3f,%.3f) gE=%.3f) eligibility=%d\n",
                     drawdownGridAndCacheValid ? 1 : 0, adjacentBrickSeamMatch ? 1 : 0, maximumSeamElevationDeltaMeters,
                     maximumSeamGradientDelta, observedNonZeroDrawdownGradient ? 1 : 0,
                     westOfSeam.solidBedElevationMeters, onSeamA.solidBedElevationMeters,
                     eastOfSeam.solidBedElevationMeters, onSeamA.macroGradientEast, eligibilityParityValid ? 1 : 0);
        return false;
    }
    return true;
}

[[nodiscard]] inline bool verifyMagmaCoastalBilinearStillWaterAndHotRimParity() {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;
    using namespace submergedOverlayParity;
    using namespace volumetricFixtures;

    const auto joltLibrary = jolt::acquireSharedJoltLibrary();
    SurfaceExplorer explorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(explorer, testEarthRadiusMeters));
    const auto directionAtChart = [&](glm::dvec2 chartMeters) noexcept -> glm::dvec3 {
        return glm::normalize(surfaceDirectionToWorld(
            explorer, {chartMeters.x / testEarthRadiusMeters, 1.0, chartMeters.y / testEarthRadiusMeters}));
    };

    const auto deepOceanPlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 288.0f, 0.0f, 0.0f);
    const auto deepSeaIcePlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 252.0f, 0.99f, 2.4f);
    std::uint32_t hint = invalidDelaunayTriangleHint;
    glm::dvec2 floeChartMeters{0.0, 0.0};
    for (int probeStep = 0; probeStep < 32; ++probeStep) {
        floeChartMeters = {static_cast<double>(probeStep) * 4.0, 0.0};
        if (sampleVolumetricTerrainColumn(explorer, *deepSeaIcePlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                          0.25, 1.0)
                .consolidatedSeaIce) {
            break;
        }
    }
    const glm::dvec3 floeDirection = directionAtChart(floeChartMeters);

    // 2. Active Magma SWE flow over coastal ocean / sea ice: removes 0 m Jolt water triangles only under present lava
    //    delta (rebuilding on Magma patchRevision) and never carves a 64 m dry ramp where mobileDepth == 0.
    const auto makeHalfCoastalMagmaFlow = [&](glm::dvec3 centerDirection, double lavaFrontEastMeters,
                                              std::uint64_t patchRevision) {
        auto snapshot = makeTestSurfaceFlowPatch(explorer, centerDirection, SurfaceFlowFluidKind::Magma, 0.0, 0.0f,
                                                 288.0f, patchRevision, false);
        for (std::size_t row = 0U; row < 24U; ++row) {
            for (std::size_t column = 0U; column < 24U; ++column) {
                const double localEastMeters = -24.0 + (static_cast<double>(column) + 0.5) * 2.0;
                if (localEastMeters >= lavaFrontEastMeters) {
                    const std::size_t cellIndex = row * 24U + column;
                    snapshot->surfaceElevationMeters[cellIndex] = 1.5;
                    snapshot->mobileDepthMeters[cellIndex] = 1.5f;
                    snapshot->temperatureKelvin[cellIndex] = 1'450.0f;
                    snapshot->bulkTemperatureKelvin[cellIndex] = 1'450.0f;
                }
            }
        }
        snapshot->maximumElevationMeters = 1.5;
        return snapshot;
    };
    const auto magmaFlowStageOne = makeHalfCoastalMagmaFlow(explorer.up, 0.0, 1U);
    const auto magmaFlowStageTwo = makeHalfCoastalMagmaFlow(explorer.up, -4.0, 2U);
    const auto seaIceCoastalMagmaFlow =
        makeHalfCoastalMagmaFlow(directionAtChart({floeChartMeters.x + 6.0, 0.0}), 0.0, 3U);

    TerrainLayers layers;
    JPH::PhysicsSystem world;
    world.Init(64, 0, 64, 64, layers, layers, layers);
    JPH::BodyID waterBody{};
    VolumetricWaterSurfaceCollisionState waterState{};
    const auto castWaterRay = [&](double eastMeters) noexcept -> bool {
        const JPH::RRayCast ray{JPH::RVec3{eastMeters, 8.0, 0.0}, JPH::Vec3{0.0f, -32.0f, 0.0f}};
        JPH::RayCastResult hit{};
        return world.GetNarrowPhaseQuery().CastRay(ray, hit);
    };

    SurfaceRelief coastalOceanRelief{.planetaryCells = deepOceanPlanet, .baseRevision = 1U, .revision = 1U};
    static_cast<void>(refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterBody, explorer, coastalOceanRelief, testEarthRadiusMeters, {0.0, 0.5, 0.0}));
    world.OptimizeBroadPhase();
    const bool openOceanHitEastBeforeLava = castWaterRay(4.0);
    coastalOceanRelief.localFlow = magmaFlowStageOne;
    const bool rebuiltOnMagmaEnter = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterBody, explorer, coastalOceanRelief, testEarthRadiusMeters, {0.0, 0.5, 0.0});
    world.OptimizeBroadPhase();
    const bool eastDeltaWaterCleared = !castWaterRay(4.0);
    const bool westUntouchedOceanPreserved = castWaterRay(-6.0);
    coastalOceanRelief.localFlow = magmaFlowStageTwo;
    const bool rebuiltOnMagmaAdvance = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterBody, explorer, coastalOceanRelief, testEarthRadiusMeters, {0.0, 0.5, 0.0});
    world.OptimizeBroadPhase();
    const bool advancedDeltaWaterCleared = !castWaterRay(-2.0);
    deactivateVolumetricWaterSurfaceCollisionBody(waterState, world, waterBody);

    const SurfaceRelief magmaSeaIceRelief{
        .planetaryCells = deepSeaIcePlanet, .localFlow = seaIceCoastalMagmaFlow, .baseRevision = 1U, .revision = 2U};
    const auto untouchedOceanColumn =
        sampleVolumetricTerrainColumn(explorer, *deepOceanPlanet, testEarthRadiusMeters, {-6.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &coastalOceanRelief, true);
    const auto untouchedSeaIceColumn =
        sampleVolumetricTerrainColumn(explorer, *deepSeaIcePlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &magmaSeaIceRelief, true);
    const auto activeLavaColumn =
        sampleVolumetricTerrainColumn(explorer, *deepOceanPlanet, testEarthRadiusMeters, {4.0, 0.0}, hint, 0.25, 1.0,
                                      nullptr, nullptr, &coastalOceanRelief, true);
    const bool magmaCoastalParityValid =
        openOceanHitEastBeforeLava && rebuiltOnMagmaEnter && eastDeltaWaterCleared && westUntouchedOceanPreserved &&
        rebuiltOnMagmaAdvance && advancedDeltaWaterCleared && untouchedOceanColumn.hasWater &&
        std::abs(untouchedOceanColumn.solidBedElevationMeters + 64.0) < 1.0e-3 && untouchedSeaIceColumn.hasWater &&
        untouchedSeaIceColumn.consolidatedSeaIce && untouchedSeaIceColumn.solidBedElevationMeters > 0.05 &&
        !activeLavaColumn.hasWater && !activeLavaColumn.consolidatedSeaIce &&
        activeLavaColumn.solidBedElevationMeters > 1.0;

    // 4. Bilinear 3D anchor interpolation: dry coast adjacent to sea ice stays strictly dry (never turns into
    //    volumetricMatterSnowFirn after live edits), shallow < 64 m shelf keeps exact geometric depth, abyssal retains
    //    2,000 m depth.
    VolumetricTerrainColumnGrid syntheticGrid{};
    syntheticGrid.anchorOriginChartMeters = {0.0, 0.0};
    syntheticGrid.anchorSpacingMeters = 10.0;
    syntheticGrid.anchorCountPerSide = 2U;
    syntheticGrid.valid = true;
    syntheticGrid.anchorColumns.resize(4U);
    VolumetricTerrainColumnContext seaIceAnchor{};
    seaIceAnchor.solidBedElevationMeters = 0.25;
    seaIceAnchor.hasWater = true;
    seaIceAnchor.consolidatedSeaIce = true;
    seaIceAnchor.seaIceBlendWeight = 0.99f;
    seaIceAnchor.stillWaterReferenceElevationMeters = 0.0;
    seaIceAnchor.waterSurfaceElevationMeters = 0.0;
    seaIceAnchor.waterDepthMeters = 80.0;
    seaIceAnchor.opticalProperties.snowIceCover = 0.99f;
    VolumetricTerrainColumnContext dryCliffAnchor{};
    dryCliffAnchor.solidBedElevationMeters = 5.0;
    dryCliffAnchor.matteAlbedoRgb = {0.18f, 0.16f, 0.14f};
    dryCliffAnchor.dryBedAlbedoRgb = dryCliffAnchor.matteAlbedoRgb;
    syntheticGrid.anchorColumns = {seaIceAnchor, dryCliffAnchor, seaIceAnchor, dryCliffAnchor};
    VolumetricTerrainColumnContext dryCoastalInterpolated =
        interpolateVolumetricTerrainColumn(syntheticGrid, {4.0, 5.0});
    VolumetricTerrainColumnContext liveEditedDryCorner = dryCoastalInterpolated;
    surfaceVolumetricTerrain::detail::finalizeLiveEditedVolumetricColumn(
        liveEditedDryCorner, liveEditedDryCorner.solidBedElevationMeters, liveEditedDryCorner.solidBedElevationMeters,
        liveEditedDryCorner.dryBedAlbedoRgb, true, {0.16f, 0.14f, 0.12f});
    const auto dryCornerMatter = evaluateVolumetricTerrainMatter(
        liveEditedDryCorner, {4.0, liveEditedDryCorner.solidBedElevationMeters, 5.0}, {0.0, 1.0, 0.0});

    VolumetricTerrainColumnContext shelfAnchor{};
    shelfAnchor.solidBedElevationMeters = -10.0;
    shelfAnchor.hasWater = true;
    shelfAnchor.stillWaterReferenceElevationMeters = 0.0;
    shelfAnchor.waterSurfaceElevationMeters = 0.0;
    shelfAnchor.waterDepthMeters = 10.0;
    VolumetricTerrainColumnContext drySlopeAnchor{};
    drySlopeAnchor.solidBedElevationMeters = 10.0;
    syntheticGrid.anchorColumns = {shelfAnchor, drySlopeAnchor, shelfAnchor, drySlopeAnchor};
    const auto shelfInterpolated = interpolateVolumetricTerrainColumn(syntheticGrid, {4.0, 5.0});
    const auto drySlopeInterpolated = interpolateVolumetricTerrainColumn(syntheticGrid, {6.0, 5.0});

    VolumetricTerrainColumnContext abyssalAnchor{};
    abyssalAnchor.solidBedElevationMeters = -64.0;
    abyssalAnchor.hasWater = true;
    abyssalAnchor.stillWaterReferenceElevationMeters = 0.0;
    abyssalAnchor.waterSurfaceElevationMeters = 0.0;
    abyssalAnchor.waterDepthMeters = 2'000.0;
    syntheticGrid.anchorColumns = {abyssalAnchor, abyssalAnchor, abyssalAnchor, abyssalAnchor};
    const auto abyssalInterpolated = interpolateVolumetricTerrainColumn(syntheticGrid, {5.0, 5.0});
    const bool bilinearAnchorParityValid =
        !dryCoastalInterpolated.hasWater && !dryCoastalInterpolated.consolidatedSeaIce &&
        dryCoastalInterpolated.waterDepthMeters == 0.0 &&
        dryCornerMatter.primaryMatterClass != volumetricMatterSnowFirn && shelfInterpolated.hasWater &&
        !shelfInterpolated.consolidatedSeaIce && std::abs(shelfInterpolated.waterDepthMeters - 2.0) < 1.0e-6 &&
        !drySlopeInterpolated.hasWater && drySlopeInterpolated.waterDepthMeters == 0.0 &&
        abyssalInterpolated.hasWater && std::abs(abyssalInterpolated.waterDepthMeters - 2'000.0) < 1.0e-6;

    // 5a. Still-water -64 m quantization anchor: +3.98 m still water + 0.05 m wave (+4.03 m) never flips floor to -56
    // m.
    auto thresholdSeaLevelPlanet = buildSyntheticWaterBasinPlanet(explorer, -120.0, 252.0f, 0.99f, 2.4f);
    std::fill(thresholdSeaLevelPlanet->hydrosphere.cellWaterSurfaceElevationMeters.begin(),
              thresholdSeaLevelPlanet->hydrosphere.cellWaterSurfaceElevationMeters.end(), 3.98);
    std::fill(thresholdSeaLevelPlanet->hydrosphere.cellWaterDepthMeters.begin(),
              thresholdSeaLevelPlanet->hydrosphere.cellWaterDepthMeters.end(), 123.98f);
    refreshPlanetarySurfaceReliefBounds(*thresholdSeaLevelPlanet);
    const auto smallWaveFlow =
        makeTestSurfaceFlowPatch(explorer, floeDirection, SurfaceFlowFluidKind::Water, 4.03, 124.03f, 252.0f, 1U, true);
    const auto punchAtFloeLedger = buildSyntheticLiveCraterLedger(floeDirection, 6.0f, 5.0f, 0.5f, 1900.0, 252.0, 1U);
    const auto hotShallowDentLedger =
        buildSyntheticLiveCraterLedger(floeDirection, 6.0f, 0.08f, 0.05f, 900.0, 252.0, 2U);
    if (!punchAtFloeLedger || !hotShallowDentLedger) {
        return false;
    }
    const SurfaceRelief stillWaterAnchorRelief{.planetaryCells = thresholdSeaLevelPlanet,
                                               .localFlow = smallWaveFlow,
                                               .liveBolideCraters = punchAtFloeLedger,
                                               .baseRevision = 1U,
                                               .revision = 5U};
    const auto stillWaterPunchedColumn =
        sampleVolumetricTerrainColumn(explorer, *thresholdSeaLevelPlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                      0.25, 1.0, nullptr, nullptr, &stillWaterAnchorRelief, true);
    const bool stillWaterQuantizationValid = stillWaterPunchedColumn.hasWater &&
                                             !stillWaterPunchedColumn.consolidatedSeaIce &&
                                             std::abs(stillWaterPunchedColumn.solidBedElevationMeters + 64.0) < 1.0e-4;

    // 5b. Hot (>= 450 K) non-punching crater rim/dent on floating sea ice clears snow/sea-ice optics in 2.5D and 3D.
    const SurfaceRelief hotDentRelief{.planetaryCells = deepSeaIcePlanet,
                                      .liveBolideCraters = hotShallowDentLedger,
                                      .baseRevision = 1U,
                                      .revision = 6U};
    double hotDentPlanarElevationMeters = 0.0;
    const auto hotDentPlanarSample =
        sampleSurfaceReliefWithHint(hotDentRelief, floeDirection, hint, &hotDentPlanarElevationMeters);
    const auto hotDentVolumetricColumn =
        sampleVolumetricTerrainColumn(explorer, *deepSeaIcePlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &hotDentRelief, true);
    const auto hotDentVolumetricMatter = evaluateVolumetricTerrainMatter(
        hotDentVolumetricColumn,
        {floeChartMeters.x, hotDentVolumetricColumn.solidBedElevationMeters, floeChartMeters.y}, {0.0, 1.0, 0.0});
    const bool hotRimOpticsCleared =
        hotDentPlanarSample.surfaceTemperatureKelvin >= hotVolcanicDrySurfaceThresholdKelvin &&
        hotDentPlanarSample.opticalProperties.snowIceCover == 0.0f &&
        hotDentPlanarSample.layerStack.snowBlanketFraction == 0.0f &&
        hotDentVolumetricColumn.surfaceTemperatureKelvin >= hotVolcanicDrySurfaceThresholdKelvin &&
        hotDentVolumetricColumn.opticalProperties.snowIceCover == 0.0f &&
        hotDentVolumetricColumn.layerStack.snowBlanketFraction == 0.0f &&
        hotDentVolumetricMatter.primaryMatterClass != volumetricMatterSnowFirn;

    if (!magmaCoastalParityValid || !bilinearAnchorParityValid || !stillWaterQuantizationValid ||
        !hotRimOpticsCleared) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricSweParity(Magma/Bilinear/P3): magma=%d bilinear=%d stillFloor=%d(%.2f) "
                     "hotRim=%d(T=%.1f snow=%.2f)\n",
                     magmaCoastalParityValid ? 1 : 0, bilinearAnchorParityValid ? 1 : 0,
                     stillWaterQuantizationValid ? 1 : 0, stillWaterPunchedColumn.solidBedElevationMeters,
                     hotRimOpticsCleared ? 1 : 0, hotDentVolumetricColumn.surfaceTemperatureKelvin,
                     hotDentVolumetricColumn.opticalProperties.snowIceCover);
        return false;
    }
    return true;
}

} // namespace derivean::engine::test::volumetricSweParity
