#pragma once

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"
#include "surface-explorer/fn/ResolveVolumetricAimLanding.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionHelpers.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"
#include "surface-volumetric-terrain/fn/EvaluateVolumetricTerrainMatter.hpp"
#include "surface-volumetric-terrain/fn/SampleVolumetricTerrainColumn.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::test {

[[nodiscard]] inline bool checkVolumetricNearFieldSurfaceAimTeleport() {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceVolumetricTerrain;
    using namespace derivean::engine::test::volumetricFixtures;

    constexpr double degreesToRadians = std::numbers::pi / 180.0;
    SurfaceExplorer baseExplorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(baseExplorer, testEarthRadiusMeters));

    const auto canyonPlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                                  .baseElevationMeters = 120.0,
                                                                                  .eastSlopeGradient = 1.15,
                                                                                  .coarseSiliciclasticMeters = 240.0f,
                                                                                  .fineSiliciclasticMeters = 160.0f,
                                                                                  .lithificationFraction = 0.90f,
                                                                                  .brittleDamage = 0.45f,
                                                                              });
    const SurfaceRelief canyonRelief{.planetaryCells = canyonPlanetary, .baseRevision = 1U, .revision = 1U};

    const auto evaluateSignedDistanceAtExplorer = [&](const SurfaceExplorer& explorer,
                                                      double elevationMeters) noexcept -> double {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        const VolumetricTerrainColumnContext column = surfaceExplorer::detail::sampleVolumetricColumnWithSlopeGradient(
            explorer, *canyonPlanetary, testEarthRadiusMeters, explorer.chartMeters, triangleHint);
        return evaluateVolumetricTerrainSignedDistanceMeters(
            column, {explorer.chartMeters.x, elevationMeters, explorer.chartMeters.y});
    };

    // 1. Aim at a 3D volumetric cliff wall within <= 160 m: hits the exact 3D surface and backs off safely into air.
    SurfaceExplorer cliffViewer = baseExplorer;
    cliffViewer.flying = false;
    cliffViewer.chartMeters = {-12.0, 0.0};
    cliffViewer.yawRadians = 0.5 * std::numbers::pi - cliffViewer.terrainChartYawOffsetRadians.value_or(0.0);
    cliffViewer.pitchRadians = 18.0 * degreesToRadians;
    cliffViewer.altitudeMeters = 2.0;

    const auto cliffDestination = resolveSurfaceAimTeleport(cliffViewer, &canyonRelief, testEarthRadiusMeters);
    if (!cliffDestination || !(cliffDestination->rayHitDistanceMeters >= 0.5) ||
        !(cliffDestination->rayHitDistanceMeters <= 160.0)) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: near-field cliff ray missed\n");
        return false;
    }
    const SurfaceExplorer hitProbe = relocateSurfaceAimExplorer(cliffViewer, cliffDestination->unitDirection,
                                                                testEarthRadiusMeters, &canyonRelief, false);
    const double landedSignedDistanceMeters =
        evaluateSignedDistanceAtExplorer(hitProbe, cliffDestination->targetFeetElevationMeters);
    if (!(landedSignedDistanceMeters > 0.0)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricAimTeleport: cliff landing embedded in solid rock (signedDistance=%.4f)\n",
                     landedSignedDistanceMeters);
        return false;
    }

    // 1b. Aim into a 3D overhang cavity toward its lower ledge: lands cleanly beneath the overhang roof.
    const volumetricCollision::OverhangColumnProbe overhang =
        volumetricCollision::locateWalkableOverhangColumn(baseExplorer, *canyonPlanetary);
    if (!overhang.found) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: failed to locate overhang fixture\n");
        return false;
    }
    SurfaceExplorer overhangViewer = baseExplorer;
    overhangViewer.flying = false;
    overhangViewer.chartMeters = {overhang.chartMeters.x - 5.0, overhang.chartMeters.y};
    overhangViewer.yawRadians = 0.5 * std::numbers::pi - overhangViewer.terrainChartYawOffsetRadians.value_or(0.0);
    const double viewerGroundMeters =
        readSurfaceExplorerGroundElevationMeters(overhangViewer, testEarthRadiusMeters, &canyonRelief);
    const double viewerEyeTargetElevationMeters = overhang.lowerFloorMeters + 0.9;
    overhangViewer.altitudeMeters = (viewerEyeTargetElevationMeters - eyeHeightMeters) - viewerGroundMeters;
    overhangViewer.pitchRadians = std::atan2(overhang.lowerFloorMeters - viewerEyeTargetElevationMeters, 5.0);
    const auto overhangDestination = resolveSurfaceAimTeleport(overhangViewer, &canyonRelief, testEarthRadiusMeters);
    if (!overhangDestination || !(overhangDestination->rayHitDistanceMeters <= 160.0) ||
        !(overhangDestination->hitSurfaceElevationMeters < overhang.ceilingMeters)) {
        std::fprintf(
            stderr, "[FAIL] VolumetricAimTeleport: under-overhang ray failed (hit=%d elev=%.3f ceiling=%.3f)\n",
            static_cast<int>(overhangDestination.has_value()),
            overhangDestination ? overhangDestination->hitSurfaceElevationMeters : 0.0, overhang.ceilingMeters);
        return false;
    }
    const SurfaceExplorer landedUnderOverhang =
        applySurfaceAimTeleport(overhangViewer, *overhangDestination, testEarthRadiusMeters, &canyonRelief);
    const double landedUnderElevationMeters =
        readSurfaceExplorerGroundElevationMeters(landedUnderOverhang, testEarthRadiusMeters, &canyonRelief) +
        landedUnderOverhang.altitudeMeters;
    if (!(landedUnderElevationMeters < overhang.upperCaprockTopMeters - 0.3)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricAimTeleport: under-overhang teleport snapped onto caprock roof "
                     "(landed=%.3f caprockTop=%.3f)\n",
                     landedUnderElevationMeters, overhang.upperCaprockTopMeters);
        return false;
    }

    // 2. Aim down at a gentler walkable volumetric plateau/slope: hit lies on F=0 within < 0.05 m and Jolt catches.
    const auto plateauPlanetary =
        buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                         .baseElevationMeters = 120.0,
                                                         .eastSlopeGradient = 0.22,
                                                         .soilThicknessMeters = 1.15f,
                                                         .budykoAridityIndex = 1.45f,
                                                         .runoffDischargeCubicMetersPerSecond = 3.0f,
                                                     });
    const SurfaceRelief plateauRelief{.planetaryCells = plateauPlanetary, .baseRevision = 2U, .revision = 2U};

    SurfaceExplorer plateauWalker = baseExplorer;
    plateauWalker.flying = false;
    plateauWalker.chartMeters = {-8.0, 0.0};
    plateauWalker.yawRadians = 0.5 * std::numbers::pi - plateauWalker.terrainChartYawOffsetRadians.value_or(0.0);
    plateauWalker.pitchRadians = -16.0 * degreesToRadians;
    plateauWalker.altitudeMeters = 4.0;

    const auto plateauDestination = resolveSurfaceAimTeleport(plateauWalker, &plateauRelief, testEarthRadiusMeters);
    if (!plateauDestination || !(plateauDestination->rayHitDistanceMeters <= 160.0)) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: near-field plateau ray missed\n");
        return false;
    }
    const SurfaceExplorer plateauHitExplorer = relocateSurfaceAimExplorer(
        plateauWalker, plateauDestination->unitDirection, testEarthRadiusMeters, &plateauRelief, false);
    std::uint32_t plateauHint = invalidDelaunayTriangleHint;
    const VolumetricTerrainColumnContext plateauColumn =
        surfaceExplorer::detail::sampleVolumetricColumnWithSlopeGradient(
            plateauHitExplorer, *plateauPlanetary, testEarthRadiusMeters, plateauHitExplorer.chartMeters, plateauHint);
    const double plateauHitSignedDistanceMeters = evaluateVolumetricTerrainSignedDistanceMeters(
        plateauColumn, {plateauHitExplorer.chartMeters.x, plateauDestination->hitSurfaceElevationMeters,
                        plateauHitExplorer.chartMeters.y});
    if (std::abs(plateauHitSignedDistanceMeters) >= 0.05) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: hit surface deviated from 3D isosurface (sdf=%.4f m)\n",
                     plateauHitSignedDistanceMeters);
        return false;
    }

    SurfaceExplorer landedPlateauWalker =
        applySurfaceAimTeleport(plateauWalker, *plateauDestination, testEarthRadiusMeters, &plateauRelief);
    SurfacePlayerCollision collision{};
    for (int frameIndex = 0; frameIndex < 45; ++frameIndex) {
        advanceSurfaceExplorer(collision, landedPlateauWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &plateauRelief);
    }
    if (!collision.hasActiveVolumetricTerrainCollision() || !landedPlateauWalker.grounded) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: volumetric Jolt failed to catch teleported walker\n");
        return false;
    }

    // 3. Aiming at open sky on a volumetric planet returns std::nullopt cleanly.
    SurfaceExplorer skyViewer = baseExplorer;
    skyViewer.flying = false;
    skyViewer.pitchRadians = 35.0 * degreesToRadians;
    skyViewer.altitudeMeters = 10.0;
    if (resolveSurfaceAimTeleport(skyViewer, &plateauRelief, testEarthRadiusMeters).has_value()) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: open sky ray unexpectedly hit\n");
        return false;
    }

    // 4. Distant high-altitude aim (> 160 m) hands off cleanly to far-field raymarch.
    SurfaceExplorer highFlyer = baseExplorer;
    highFlyer.flying = true;
    highFlyer.altitudeMeters = 500.0;
    highFlyer.pitchRadians = -45.0 * degreesToRadians;
    const auto farDestination = resolveSurfaceAimTeleport(highFlyer, &plateauRelief, testEarthRadiusMeters);
    if (!farDestination || !(farDestination->rayHitDistanceMeters > 160.0)) {
        std::fprintf(stderr, "[FAIL] VolumetricAimTeleport: far-field handoff beyond 160 m failed\n");
        return false;
    }

    std::printf("[volumetric-aim-teleport] PASS cliffDistance=%.1fm(clearDistance=%.3fm) "
                "overhangLedge=%.2fm(ceiling=%.2fm) plateauDistance=%.1fm(hitDistance=%.4fm) skyMiss=ok "
                "farDistance=%.1fm\n",
                cliffDestination->rayHitDistanceMeters, landedSignedDistanceMeters,
                overhangDestination->hitSurfaceElevationMeters, overhang.ceilingMeters,
                plateauDestination->rayHitDistanceMeters, plateauHitSignedDistanceMeters,
                farDestination->rayHitDistanceMeters);
    return true;
}

} // namespace derivean::engine::test
