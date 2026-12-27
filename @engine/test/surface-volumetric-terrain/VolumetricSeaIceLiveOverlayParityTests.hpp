// Cohesive volumetric sea-ice Jolt companion water-surface collision invalidation, punch-through parity, Scale C
// 3D voxel retained sea-ice optics, and active Water SWE wave/drawdown regression suite (493 lines).
#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/EvaluateVolumetricSurfaceSupport.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/fn/RefreshVolumetricWaterSurfaceCollisionBody.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricShallowWaterAndAnchorParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
#include <Jolt/Physics/Collision/Shape/SubShapeID.h>
#include <Jolt/Physics/PhysicsSystem.h>

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test::volumetricSeaIceParity {

[[nodiscard]] inline bool castDownwardWorldRayElevationMeters(const JPH::PhysicsSystem& world, double eastMeters,
                                                              double southMeters, double& hitElevationMetersOut) {
    const JPH::RRayCast ray{JPH::RVec3{eastMeters, 8.0, southMeters}, JPH::Vec3{0.0f, -32.0f, 0.0f}};
    JPH::RayCastResult hitResult{};
    if (!world.GetNarrowPhaseQuery().CastRay(ray, hitResult)) {
        return false;
    }
    hitElevationMetersOut = 8.0 - 32.0 * static_cast<double>(hitResult.mFraction);
    return true;
}

[[nodiscard]] inline bool checkVolumetricSeaIceLiveOverlayAndWaterCollisionParity() {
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

    const auto deepPolarPlanet = buildSyntheticWaterBasinPlanet(explorer, -80.0, 252.0f, 0.99f, 2.4f);
    const auto fjordPolarPlanet = buildSyntheticWaterBasinPlanet(explorer, -10.0, 252.0f, 0.99f, 2.4f);
    const SurfaceRelief deepBaseRelief{.planetaryCells = deepPolarPlanet, .baseRevision = 1U, .revision = 1U};

    std::uint32_t hint = invalidDelaunayTriangleHint;
    glm::dvec2 floeChartMeters{0.0, 0.0};
    bool foundFloe = false;
    for (int probeStep = 0; probeStep < 32; ++probeStep) {
        floeChartMeters = {static_cast<double>(probeStep) * 4.0, 0.0};
        const auto probeColumn =
            sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                          0.25, 1.0, nullptr, nullptr, &deepBaseRelief, true);
        if (probeColumn.consolidatedSeaIce && probeColumn.solidBedElevationMeters > 0.05) {
            foundFloe = true;
            break;
        }
    }
    const glm::dvec3 floeDirection = directionAtChart(floeChartMeters);
    const glm::dvec3 distantDirection = directionAtChart({floeChartMeters.x + 240.0, floeChartMeters.y});

    const auto distantCraterLedger =
        buildSyntheticLiveCraterLedger(distantDirection, 8.0f, 4.0f, 0.8f, 252.0, 252.0, 1U);
    const auto distantFissureLedger = buildSyntheticLiveFissureLedger(explorer, distantDirection, 2.75, 1U);
    const auto shallowDentLedger = buildSyntheticLiveCraterLedger(floeDirection, 8.0f, 0.12f, 0.05f, 252.0, 252.0, 2U);
    const auto shallowFissureLedger = buildSyntheticLiveFissureLedger(explorer, floeDirection, 0.16, 2U);
    const auto punchingCraterLedger =
        buildSyntheticLiveCraterLedger(floeDirection, 6.0f, 4.0f, 0.8f, 1900.0, 252.0, 3U);
    const auto punchingFissureLedger = buildSyntheticLiveFissureLedger(explorer, floeDirection, 2.75, 3U);
    if (!foundFloe || !distantCraterLedger || !distantFissureLedger || !shallowDentLedger || !shallowFissureLedger ||
        !punchingCraterLedger || !punchingFissureLedger) {
        return false;
    }

    // 1. Jolt volumetric waterSurfaceBody sea-ice punch-through parity + selective live-ledger invalidation.
    TerrainLayers layers;
    JPH::PhysicsSystem world;
    world.Init(64, 0, 64, 64, layers, layers, layers);
    JPH::BodyID waterSurfaceBody{};
    VolumetricWaterSurfaceCollisionState waterState{};
    const glm::dvec3 feetMeters{floeChartMeters.x, 0.25, floeChartMeters.y};

    SurfaceRelief fjordRelief{.planetaryCells = fjordPolarPlanet, .baseRevision = 1U, .revision = 1U};
    const bool initialRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    const bool intactIceHasNoWaterBody =
        !initialRebuilt && waterState.valid && !waterState.active && waterSurfaceBody.IsInvalid();

    // Distant edits outside the 20 m x 20 m patch must not trigger a water-surface rebuild.
    fjordRelief.liveBolideCraters = distantCraterLedger;
    fjordRelief.liveSeismicEdits = distantFissureLedger;
    const bool distantRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);

    // Swapping directly from a distant ledger (rev=1) to an overlapping punching ledger with the SAME ledgerRevision=1
    // on the same brick must still invalidate and emit the 0.0 m water surface.
    const auto sameRevisionPunchCraterLedger =
        buildSyntheticLiveCraterLedger(floeDirection, 5.0f, 4.0f, 0.8f, 1900.0, 252.0, 1U);
    const auto shiftedSameRevisionCraterLedger = buildSyntheticLiveCraterLedger(
        directionAtChart({floeChartMeters.x + 5.0, floeChartMeters.y}), 4.0f, 4.0f, 0.8f, 1900.0, 252.0, 1U);
    const auto sameRevisionPunchFissureLedger = buildSyntheticLiveFissureLedger(explorer, floeDirection, 2.75, 1U);
    if (!sameRevisionPunchCraterLedger || !shiftedSameRevisionCraterLedger || !sameRevisionPunchFissureLedger) {
        return false;
    }
    fjordRelief.liveBolideCraters = sameRevisionPunchCraterLedger;
    fjordRelief.liveSeismicEdits.reset();
    const bool sameRevisionCraterRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    world.OptimizeBroadPhase();
    double sameRevisionCraterHitMeters = -999.0;
    const bool sameRevisionCraterHit =
        castDownwardWorldRayElevationMeters(world, floeChartMeters.x, floeChartMeters.y, sameRevisionCraterHitMeters);

    // Thermal cooling tick (new copy-on-write shared_ptr, bumped thermalBucketRevision, identical geometry & revision)
    // must NOT trigger a spurious water-surface rebuild.
    auto cooledSameRevisionCraterLedger =
        std::make_shared<surfaceBolides::LiveBolideCraterLedger>(*sameRevisionPunchCraterLedger);
    cooledSameRevisionCraterLedger->thermalBucketRevision = 4U;
    cooledSameRevisionCraterLedger->currentTimestamp.wholeSeconds += 120;
    fjordRelief.liveBolideCraters = cooledSameRevisionCraterLedger;
    const bool thermalCoolingRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);

    // Swapping directly between two distinct overlapping ledgers with identical ledgerRevision=1 must rebuild.
    fjordRelief.liveBolideCraters = shiftedSameRevisionCraterLedger;
    const bool shiftedSameRevisionRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    world.OptimizeBroadPhase();
    double shiftedCraterHitMeters = -999.0;
    const bool shiftedCraterHit =
        castDownwardWorldRayElevationMeters(world, floeChartMeters.x + 5.0, floeChartMeters.y, shiftedCraterHitMeters);

    // Same-revision overlap transition for seismic ledger (distant rev=1 -> punching rev=1).
    fjordRelief.liveBolideCraters.reset();
    fjordRelief.liveSeismicEdits = distantFissureLedger;
    static_cast<void>(refreshVolumetricWaterSurfaceCollisionBody(waterState, world, waterSurfaceBody, explorer,
                                                                 fjordRelief, testEarthRadiusMeters, feetMeters));
    fjordRelief.liveSeismicEdits = sameRevisionPunchFissureLedger;
    const bool sameRevisionFissureRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    world.OptimizeBroadPhase();
    double sameRevisionFissureHitMeters = -999.0;
    const bool sameRevisionFissureHit =
        castDownwardWorldRayElevationMeters(world, floeChartMeters.x, floeChartMeters.y, sameRevisionFissureHitMeters);

    // Non-punching shallow dent on floating sea ice keeps consolidated ice solid (zero water body triangles).
    fjordRelief.liveBolideCraters = shallowDentLedger;
    fjordRelief.liveSeismicEdits.reset();
    const bool shallowDentRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    const bool shallowDentHasNoWaterBody = shallowDentRebuilt && !waterState.active && waterSurfaceBody.IsInvalid();

    // Punching bolide crater rebuilds waterSurfaceBody on ledger revision bump and emits a 0.0 m liquid water triangle.
    fjordRelief.liveBolideCraters = punchingCraterLedger;
    const bool punchingCraterRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    world.OptimizeBroadPhase();
    double craterWaterHitMeters = -999.0;
    const bool craterWaterHit =
        castDownwardWorldRayElevationMeters(world, floeChartMeters.x, floeChartMeters.y, craterWaterHitMeters);
    const bool steadyCraterRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);

    // Adjacent edge transition around the punched ice hole must stay flat at ~0.0 m (never drop toward -10 m seabed).
    double minimumEdgeHitMeters = 0.0;
    for (int offsetStep = 1; offsetStep <= 7; ++offsetStep) {
        double edgeHitMeters = 0.0;
        if (castDownwardWorldRayElevationMeters(world, floeChartMeters.x + static_cast<double>(offsetStep),
                                                floeChartMeters.y, edgeHitMeters)) {
            minimumEdgeHitMeters = std::min(minimumEdgeHitMeters, edgeHitMeters);
        }
    }

    // Punching seismic fissure rebuilds waterSurfaceBody on seismic ledger revision bump and supports at 0.0 m.
    fjordRelief.liveBolideCraters.reset();
    fjordRelief.liveSeismicEdits = punchingFissureLedger;
    const bool punchingFissureRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    world.OptimizeBroadPhase();
    double fissureWaterHitMeters = -999.0;
    const bool fissureWaterHit =
        castDownwardWorldRayElevationMeters(world, floeChartMeters.x, floeChartMeters.y, fissureWaterHitMeters);

    // Retiring the live fissure removes the companion water body cleanly.
    fjordRelief.liveSeismicEdits.reset();
    const bool retiredRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    const bool retiredBodyRemoved = retiredRebuilt && !waterState.active && waterSurfaceBody.IsInvalid();
    deactivateVolumetricWaterSurfaceCollisionBody(waterState, world, waterSurfaceBody);

    const bool sameRevisionTransitionsValid =
        sameRevisionCraterRebuilt && sameRevisionCraterHit && std::abs(sameRevisionCraterHitMeters) < 1.0e-3 &&
        !thermalCoolingRebuilt && shiftedSameRevisionRebuilt && shiftedCraterHit &&
        std::abs(shiftedCraterHitMeters) < 1.0e-3 && sameRevisionFissureRebuilt && sameRevisionFissureHit &&
        std::abs(sameRevisionFissureHitMeters) < 1.0e-3;
    const bool joltWaterCollisionParityValid =
        intactIceHasNoWaterBody && !distantRebuilt && sameRevisionTransitionsValid && shallowDentHasNoWaterBody &&
        punchingCraterRebuilt && !steadyCraterRebuilt && craterWaterHit && std::abs(craterWaterHitMeters) < 1.0e-3 &&
        minimumEdgeHitMeters > -0.05 && punchingFissureRebuilt && fissureWaterHit &&
        std::abs(fissureWaterHitMeters) < 1.0e-3 && retiredBodyRemoved;

    // 2. Scale C 3D volumetric retained floating sea-ice optics (non-punching dent, rim, apron, shallow fissure)
    //    and seabed/open-water parity (punching crater & fissure on deep -80 m ocean and shallow -10 m fjord).
    const SurfaceRelief deepDentRelief{
        .planetaryCells = deepPolarPlanet, .liveBolideCraters = shallowDentLedger, .baseRevision = 1U, .revision = 2U};
    const SurfaceRelief deepShallowFissureRelief{.planetaryCells = deepPolarPlanet,
                                                 .liveSeismicEdits = shallowFissureLedger,
                                                 .baseRevision = 1U,
                                                 .revision = 3U};
    const SurfaceRelief deepPunchCraterRelief{.planetaryCells = deepPolarPlanet,
                                              .liveBolideCraters = punchingCraterLedger,
                                              .baseRevision = 1U,
                                              .revision = 4U};
    const SurfaceRelief fjordPunchCraterRelief{.planetaryCells = fjordPolarPlanet,
                                               .liveBolideCraters = punchingCraterLedger,
                                               .baseRevision = 1U,
                                               .revision = 5U};

    const auto evaluateMatterAtSurface = [](const VolumetricTerrainColumnContext& column) noexcept {
        return evaluateVolumetricTerrainMatter(
            column, {column.chartPositionMeters.x, column.solidBedElevationMeters, column.chartPositionMeters.y},
            {0.0, 1.0, 0.0});
    };
    const auto computeLuminance = [](glm::vec3 linearAlbedoRgb) noexcept {
        return 0.2126f * linearAlbedoRgb.r + 0.7152f * linearAlbedoRgb.g + 0.0722f * linearAlbedoRgb.b;
    };

    const auto dentColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &deepDentRelief, true);
    const auto dentMatter = evaluateMatterAtSurface(dentColumn);
    const auto shallowFissureColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &deepShallowFissureRelief, true);
    const auto shallowFissureMatter = evaluateMatterAtSurface(shallowFissureColumn);
    const glm::dvec2 rimChartMeters{floeChartMeters.x + 6.0, floeChartMeters.y};
    const auto rimColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, rimChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &deepPunchCraterRelief, true);
    const auto rimMatter = evaluateMatterAtSurface(rimColumn);
    const glm::dvec2 apronChartMeters{floeChartMeters.x + 8.5, floeChartMeters.y};
    const auto apronColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, apronChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &deepPunchCraterRelief, true);
    const auto apronMatter = evaluateMatterAtSurface(apronColumn);

    const std::int32_t dentBrickOriginEast = static_cast<std::int32_t>(std::floor(floeChartMeters.x / 4.0)) * 4;
    const VolumetricTerrainColumnGrid dentGrid = sampleVolumetricTerrainColumnGrid(
        explorer, *deepPolarPlanet, testEarthRadiusMeters, dentBrickOriginEast, 0, 4U, &deepDentRelief);
    const std::size_t gridOriginSlot =
        static_cast<std::size_t>(volumetricBrickApronCells) * dentGrid.cornerCountPerSide + volumetricBrickApronCells;
    const VolumetricTerrainColumnContext& dentGridColumn = dentGrid.cornerColumns[gridOriginSlot];
    const auto dentGridMatter = evaluateMatterAtSurface(dentGridColumn);

    const auto isRetainedVolumetricSeaIce = [&](const VolumetricTerrainColumnContext& column,
                                                const VolumetricTerrainMatterSample& matter) noexcept {
        return column.overriddenByLiveSurfaceEdit && column.hasWater && column.consolidatedSeaIce &&
               column.waterDepthMeters >= 79.0 && column.solidBedElevationMeters > 0.02 &&
               column.opticalProperties.snowIceCover > 0.5f && column.layerStack.snowBlanketFraction > 0.5f &&
               matter.primaryMatterClass == volumetricMatterSnowFirn && matter.roughness < 0.55f &&
               computeLuminance(matter.mineralogyAlbedoRgb) > 0.25f;
    };

    const auto deepPunchedColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &deepPunchCraterRelief, true);
    const auto deepPunchedMatter = evaluateMatterAtSurface(deepPunchedColumn);
    const auto fjordPunchedColumn =
        sampleVolumetricTerrainColumn(explorer, *fjordPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &fjordPunchCraterRelief, true);
    const auto fjordPunchedMatter = evaluateMatterAtSurface(fjordPunchedColumn);
    double fjordReliefElevationMeters = 0.0;
    const auto fjordPunchedReliefSample =
        sampleSurfaceReliefWithHint(fjordPunchCraterRelief, floeDirection, hint, &fjordReliefElevationMeters);
    const SurfaceRelief fjordPunchFissureRelief{.planetaryCells = fjordPolarPlanet,
                                                .liveSeismicEdits = punchingFissureLedger,
                                                .baseRevision = 1U,
                                                .revision = 6U};
    const auto fjordFissureColumn =
        sampleVolumetricTerrainColumn(explorer, *fjordPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &fjordPunchFissureRelief, true);
    const auto fjordFissureMatter = evaluateMatterAtSurface(fjordFissureColumn);
    const double expectedFjordBedMeters = fjordPunchedReliefSample.oceanSurfaceDecomposition.solidBedElevationMeters;
    const double expectedFjordDepthMeters =
        fjordPunchedReliefSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters;

    const bool volumetricRetainedIceValid = isRetainedVolumetricSeaIce(dentColumn, dentMatter) &&
                                            isRetainedVolumetricSeaIce(shallowFissureColumn, shallowFissureMatter) &&
                                            isRetainedVolumetricSeaIce(rimColumn, rimMatter) &&
                                            isRetainedVolumetricSeaIce(apronColumn, apronMatter) && dentGrid.valid &&
                                            isRetainedVolumetricSeaIce(dentGridColumn, dentGridMatter);
    const bool volumetricPunchedHoleValid =
        deepPunchedColumn.overriddenByLiveSurfaceEdit && deepPunchedColumn.hasWater &&
        !deepPunchedColumn.consolidatedSeaIce && std::abs(deepPunchedColumn.waterSurfaceElevationMeters) < 1.0e-6 &&
        deepPunchedColumn.waterDepthMeters >= 74.0 &&
        std::abs(deepPunchedColumn.solidBedElevationMeters + 64.0) < 1.0e-4 &&
        deepPunchedColumn.opticalProperties.snowIceCover == 0.0f &&
        deepPunchedMatter.primaryMatterClass != volumetricMatterSnowFirn &&
        glm::length(deepPunchedMatter.mineralogyAlbedoRgb - volumetricDeepOceanAbyssalScatterRgb) < 1.0e-4f &&
        fjordPunchedColumn.hasWater && !fjordPunchedColumn.consolidatedSeaIce &&
        std::abs(fjordReliefElevationMeters) < 1.0e-6 && expectedFjordBedMeters < -4.0 &&
        std::abs(fjordPunchedColumn.solidBedElevationMeters - expectedFjordBedMeters) < 1.0e-4 &&
        std::abs(fjordPunchedColumn.waterDepthMeters - expectedFjordDepthMeters) < 1.0e-4 &&
        fjordPunchedMatter.primaryMatterClass != volumetricMatterSnowFirn && fjordFissureColumn.hasWater &&
        !fjordFissureColumn.consolidatedSeaIce &&
        std::abs(fjordFissureColumn.solidBedElevationMeters - expectedFjordBedMeters) < 1.0e-4 &&
        fjordFissureMatter.primaryMatterClass != volumetricMatterSnowFirn;

    // 3. Scale C active Water SWE flow parity on floating polar sea ice:
    //    (a) +0.50 m SWE wave crest + shallow dent & raised rim retain consolidated sea ice (no liquid water body);
    //    (b) -0.50 m SWE wave trough + -0.45 m crater punch through to -0.50 m liquid water across column, support,
    //        and Jolt waterSurfaceBody;
    //    (c) shallow coastal sea-ice drawdown restores true seafloor bed elevation, dryBedAlbedoRgb, and 0 wetness.
    const auto makePolarWaterFlow = [&](double surfaceElevationMeters, float mobileDepthMeters,
                                        std::uint64_t patchRevision) {
        auto snapshot = std::make_shared<LocalSurfaceFlowSnapshot>();
        snapshot->fluidKind = SurfaceFlowFluidKind::Water;
        snapshot->centerDirectionUnit = floeDirection;
        snapshot->eastAxisUnit = explorer.east;
        snapshot->southAxisUnit = explorer.south;
        snapshot->planetRadiusMeters = testEarthRadiusMeters;
        snapshot->halfExtentMeters = 16.0;
        snapshot->cellSpacingMeters = 2.0;
        snapshot->edgeBlendMarginMeters = 2.0;
        snapshot->minimumNormalDot = std::cos(32.0 / testEarthRadiusMeters);
        snapshot->gridSideCells = 16U;
        snapshot->patchRevision = patchRevision;
        snapshot->hasActiveMobileFlow = true;
        snapshot->carriesObstacleAwareWaves = true;
        snapshot->surfaceElevationMeters.assign(256U, surfaceElevationMeters);
        snapshot->temperatureKelvin.assign(256U, 252.0f);
        snapshot->liquidMassFraction.assign(256U, 1.0f);
        snapshot->mobileDepthMeters.assign(256U, mobileDepthMeters);
        snapshot->matteAlbedoRgb.assign(256U, glm::vec3{0.02f, 0.05f, 0.09f});
        snapshot->initialWaterMask.assign(256U, 1U);
        snapshot->waveExposureFraction.assign(256U, 0.0f);
        snapshot->breakingFoamFraction.assign(256U, 0.0f);
        return snapshot;
    };

    const auto waveCrestFlow = makePolarWaterFlow(0.50, 80.5f, 1U);
    const auto waveTroughFlow = makePolarWaterFlow(-0.50, 79.5f, 2U);
    const auto drawdownFlow = makePolarWaterFlow(-2.0, 0.0f, 3U);
    const auto mediumTroughCraterLedger =
        buildSyntheticLiveCraterLedger(floeDirection, 6.0f, 0.45f, 0.10f, 252.0, 252.0, 4U);
    if (!mediumTroughCraterLedger) {
        return false;
    }

    const SurfaceRelief waveCrestDentRelief{
        .planetaryCells = deepPolarPlanet,
        .localFlow = waveCrestFlow,
        .liveBolideCraters = shallowDentLedger,
        .baseRevision = 1U,
        .revision = 7U,
    };
    const SurfaceRelief waveCrestRimRelief{
        .planetaryCells = deepPolarPlanet,
        .localFlow = waveCrestFlow,
        .liveBolideCraters = punchingCraterLedger,
        .baseRevision = 1U,
        .revision = 8U,
    };
    const auto crestDentColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &waveCrestDentRelief, true);
    const auto crestDentMatter = evaluateMatterAtSurface(crestDentColumn);
    const auto crestDentSupport = surfaceExplorer::detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
        explorer, waveCrestDentRelief, testEarthRadiusMeters, floeChartMeters, hint);
    const double patchOriginEastMeters = std::floor(floeChartMeters.x / 4.0) * 4.0 - 8.0;
    const double patchOriginSouthMeters = std::floor(floeChartMeters.y / 4.0) * 4.0 - 8.0;
    const auto crestDentWaterShape =
        buildVolumetricWaterSurfaceCollisionShape(explorer, waveCrestDentRelief, waveCrestFlow.get(), true,
                                                  testEarthRadiusMeters, patchOriginEastMeters, patchOriginSouthMeters);
    const auto crestRimColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, rimChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &waveCrestRimRelief, true);
    const auto crestRimMatter = evaluateMatterAtSurface(crestRimColumn);
    const auto crestRimSupport = surfaceExplorer::detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
        explorer, waveCrestRimRelief, testEarthRadiusMeters, rimChartMeters, hint);
    const bool waveCrestParityValid = isRetainedVolumetricSeaIce(crestDentColumn, crestDentMatter) &&
                                      crestDentColumn.solidBedElevationMeters > 0.55 &&
                                      std::abs(crestDentColumn.waterSurfaceElevationMeters - 0.50) < 1.0e-3 &&
                                      !crestDentSupport.has_value() && !crestDentWaterShape &&
                                      isRetainedVolumetricSeaIce(crestRimColumn, crestRimMatter) &&
                                      crestRimColumn.solidBedElevationMeters > 0.85 && !crestRimSupport.has_value();

    const SurfaceRelief waveTroughPunchRelief{
        .planetaryCells = deepPolarPlanet,
        .localFlow = waveTroughFlow,
        .liveBolideCraters = mediumTroughCraterLedger,
        .baseRevision = 1U,
        .revision = 9U,
    };
    const auto troughPunchColumn =
        sampleVolumetricTerrainColumn(explorer, *deepPolarPlanet, testEarthRadiusMeters, floeChartMeters, hint, 0.25,
                                      1.0, nullptr, nullptr, &waveTroughPunchRelief, true);
    const auto troughPunchSupport = surfaceExplorer::detail::evaluateVolumetricColumnTopSurfaceElevationMeters(
        explorer, waveTroughPunchRelief, testEarthRadiusMeters, floeChartMeters, hint);
    const auto troughWaterShape =
        buildVolumetricWaterSurfaceCollisionShape(explorer, waveTroughPunchRelief, waveTroughFlow.get(), true,
                                                  testEarthRadiusMeters, patchOriginEastMeters, patchOriginSouthMeters);
    double troughWaterHitMeters = -999.0;
    bool troughWaterHit = false;
    if (troughWaterShape) {
        const JPH::RayCast localRay{
            JPH::Vec3{static_cast<float>(floeChartMeters.x - patchOriginEastMeters), 8.0f,
                      static_cast<float>(floeChartMeters.y - patchOriginSouthMeters)},
            JPH::Vec3{0.0f, -32.0f, 0.0f},
        };
        JPH::RayCastResult localHit{};
        if (troughWaterShape->CastRay(localRay, JPH::SubShapeIDCreator(), localHit)) {
            troughWaterHit = true;
            troughWaterHitMeters = 8.0 - 32.0 * static_cast<double>(localHit.mFraction);
        }
    }
    const bool waveTroughPunchValid = troughPunchColumn.overriddenByLiveSurfaceEdit && troughPunchColumn.hasWater &&
                                      !troughPunchColumn.consolidatedSeaIce &&
                                      std::abs(troughPunchColumn.waterSurfaceElevationMeters + 0.50) < 1.0e-3 &&
                                      troughPunchSupport.has_value() && std::abs(*troughPunchSupport + 0.50) < 1.0e-3 &&
                                      troughWaterHit && std::abs(troughWaterHitMeters + 0.50) < 1.0e-3;

    const auto coastalDrawdownPlanet = buildSyntheticWaterBasinPlanet(explorer, -1.5, 252.0f, 0.99f, 1.2f);
    const SurfaceRelief coastalBaseRelief{.planetaryCells = coastalDrawdownPlanet, .baseRevision = 2U, .revision = 1U};
    const auto coastalBaseColumn =
        sampleVolumetricTerrainColumn(explorer, *coastalDrawdownPlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                      0.25, 1.0, nullptr, nullptr, &coastalBaseRelief, true);
    const double expectedCoastalTrueBedMeters =
        coastalBaseColumn.waterSurfaceElevationMeters - coastalBaseColumn.waterDepthMeters;
    const SurfaceRelief coastalDrawdownRelief{
        .planetaryCells = coastalDrawdownPlanet,
        .localFlow = drawdownFlow,
        .baseRevision = 2U,
        .revision = 2U,
    };
    const auto coastalDrawdownColumn =
        sampleVolumetricTerrainColumn(explorer, *coastalDrawdownPlanet, testEarthRadiusMeters, floeChartMeters, hint,
                                      0.25, 1.0, nullptr, nullptr, &coastalDrawdownRelief, true);
    const bool coastalDrawdownValid =
        coastalBaseColumn.consolidatedSeaIce && !coastalDrawdownColumn.hasWater &&
        !coastalDrawdownColumn.consolidatedSeaIce && coastalDrawdownColumn.seaIceBlendWeight == 0.0f &&
        coastalDrawdownColumn.seabedWetnessFraction == 0.0f &&
        std::abs(coastalDrawdownColumn.solidBedElevationMeters - expectedCoastalTrueBedMeters) < 1.0e-4 &&
        glm::length(coastalDrawdownColumn.matteAlbedoRgb - coastalBaseColumn.dryBedAlbedoRgb) < 1.0e-5f;

    if (!joltWaterCollisionParityValid || !volumetricRetainedIceValid || !volumetricPunchedHoleValid ||
        !waveCrestParityValid || !waveTroughPunchValid || !coastalDrawdownValid) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricSeaIceLiveOverlayParity: joltWater=%d sameRev=%d retainedIce=%d punchedHole=%d "
                     "waveCrest=%d waveTrough=%d drawdown=%d (craterHit=%d@%.3f edgeMin=%.3f fissureHit=%d@%.3f "
                     "crestDentY=%.3f troughHit=%d@%.3f drawdownBed=%.3f expBed=%.3f)\n",
                     joltWaterCollisionParityValid ? 1 : 0, sameRevisionTransitionsValid ? 1 : 0,
                     volumetricRetainedIceValid ? 1 : 0, volumetricPunchedHoleValid ? 1 : 0,
                     waveCrestParityValid ? 1 : 0, waveTroughPunchValid ? 1 : 0, coastalDrawdownValid ? 1 : 0,
                     craterWaterHit ? 1 : 0, craterWaterHitMeters, minimumEdgeHitMeters, fissureWaterHit ? 1 : 0,
                     fissureWaterHitMeters, crestDentColumn.solidBedElevationMeters, troughWaterHit ? 1 : 0,
                     troughWaterHitMeters, coastalDrawdownColumn.solidBedElevationMeters, expectedCoastalTrueBedMeters);
        return false;
    }
    if (!volumetricShallowWaterParity::verifyVolumetricWaterBrickGridSeamAndEligibility() ||
        !volumetricShallowWaterParity::verifyMagmaCoastalBilinearStillWaterAndHotRimParity()) {
        return false;
    }
    std::printf(
        "[volumetric-seaice-parity] PASS craterWaterY=%.3f m fissureWaterY=%.3f m sameRev=ok "
        "crestDentY=%.3f m troughWaterY=%.3f m drawdownBed=%.3f m dentLuma=%.3f deepBed=%.1f m fjordBed=%.1f m\n",
        craterWaterHitMeters, fissureWaterHitMeters, crestDentColumn.solidBedElevationMeters, troughWaterHitMeters,
        coastalDrawdownColumn.solidBedElevationMeters, computeLuminance(dentMatter.mineralogyAlbedoRgb),
        deepPunchedColumn.solidBedElevationMeters, fjordPunchedColumn.solidBedElevationMeters);
    return true;
}

} // namespace derivean::engine::test::volumetricSeaIceParity
