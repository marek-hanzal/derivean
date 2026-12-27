// Cohesive volumetric sea-ice Jolt companion water-surface collision invalidation, punch-through parity, and Scale C
// 3D voxel retained sea-ice optics regression suite (290 lines).
#pragma once

#include "jolt/service/JoltLibrary.hpp"
#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/fn/RefreshVolumetricWaterSurfaceCollisionBody.hpp"
#include "surface-player-collision/service/JoltSurfaceWorldLayers.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-volumetric-terrain/SubmergedLiveOverlayParityTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <Jolt/Jolt.h>

#include <Jolt/Physics/Collision/CastResult.h>
#include <Jolt/Physics/Collision/RayCast.h>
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

    // Non-punching shallow dent on floating sea ice keeps consolidated ice solid (zero water body triangles).
    fjordRelief.liveBolideCraters = shallowDentLedger;
    fjordRelief.liveSeismicEdits.reset();
    const bool shallowDentRebuilt = refreshVolumetricWaterSurfaceCollisionBody(
        waterState, world, waterSurfaceBody, explorer, fjordRelief, testEarthRadiusMeters, feetMeters);
    const bool shallowDentHasNoWaterBody = !shallowDentRebuilt && !waterState.active && waterSurfaceBody.IsInvalid();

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

    const bool joltWaterCollisionParityValid =
        intactIceHasNoWaterBody && !distantRebuilt && shallowDentHasNoWaterBody && punchingCraterRebuilt &&
        !steadyCraterRebuilt && craterWaterHit && std::abs(craterWaterHitMeters) < 1.0e-3 &&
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

    if (!joltWaterCollisionParityValid || !volumetricRetainedIceValid || !volumetricPunchedHoleValid) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricSeaIceLiveOverlayParity: joltWater=%d retainedIce=%d punchedHole=%d "
                     "(craterHit=%d@%.3f edgeMin=%.3f fissureHit=%d@%.3f dentClass=%u rimClass=%u deepBed=%.2f "
                     "fjordBed=%.2f)\n",
                     joltWaterCollisionParityValid ? 1 : 0, volumetricRetainedIceValid ? 1 : 0,
                     volumetricPunchedHoleValid ? 1 : 0, craterWaterHit ? 1 : 0, craterWaterHitMeters,
                     minimumEdgeHitMeters, fissureWaterHit ? 1 : 0, fissureWaterHitMeters,
                     static_cast<unsigned>(dentMatter.primaryMatterClass),
                     static_cast<unsigned>(rimMatter.primaryMatterClass), deepPunchedColumn.solidBedElevationMeters,
                     fjordPunchedColumn.solidBedElevationMeters);
        return false;
    }
    std::printf("[volumetric-seaice-parity] PASS craterWaterY=%.3f m fissureWaterY=%.3f m edgeMinY=%.3f m "
                "dentLuma=%.3f rimClass=%u deepBed=%.1f m fjordBed=%.1f m\n",
                craterWaterHitMeters, fissureWaterHitMeters, minimumEdgeHitMeters,
                computeLuminance(dentMatter.mineralogyAlbedoRgb), static_cast<unsigned>(rimMatter.primaryMatterClass),
                deepPunchedColumn.solidBedElevationMeters, fjordPunchedColumn.solidBedElevationMeters);
    return true;
}

} // namespace derivean::engine::test::volumetricSeaIceParity
