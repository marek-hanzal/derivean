#include "surface-volumetric-terrain/VolumetricTerrainCollisionTests.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCollisionHelpers.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainCoreChecks.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainFallbackTests.hpp"
#include "surface-volumetric-terrain/VolumetricTerrainTestFixtures.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::engine::test::volumetricCollision {

bool checkVolumetricTerrainCollisionAndFlight() {
    using namespace derivean::engine::surfaceExplorer;
    using namespace derivean::engine::surfaceVolumetricTerrain;
    using namespace derivean::engine::test::volumetricFixtures;

    SurfaceExplorer baseExplorer = makeMidLatitudeVolumetricExplorer();
    static_cast<void>(alignTerrainChart(baseExplorer, testEarthRadiusMeters));
    const auto basePlanetary = buildSyntheticVolumetricPlanet(baseExplorer, SyntheticVolumetricPlanetConfiguration{
                                                                                .baseElevationMeters = 118.0,
                                                                                .eastSlopeGradient = 0.0,
                                                                                .coarseSiliciclasticMeters = 240.0f,
                                                                                .fineSiliciclasticMeters = 160.0f,
                                                                                .lithificationFraction = 0.90f,
                                                                            });
    auto stratifiedCache = std::make_shared<stratifiedContinuum::StratifiedMatterVolumeTileCache>();
    stratifiedCache->registerMutableTile(
        volumetricCoreChecks::buildOverhangTestStratifiedTile(baseExplorer, 118.0, 120.06, 122.2));
    const SurfaceRelief overhangRelief{
        .planetaryCells = basePlanetary,
        .stratifiedContinuumCache = stratifiedCache,
        .baseRevision = 1U,
        .revision = 1U,
    };
    const OverhangColumnProbe overhang = locateWalkableOverhangColumn(baseExplorer, *basePlanetary, &overhangRelief);
    if (!overhang.found) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: failed to locate walkable 3D overhang cavity\n");
        return false;
    }

    SurfacePlayerCollision collision{};
    constexpr double frameSeconds = 1.0 / 60.0;
    const auto readFeetElevation = [&](const SurfaceExplorer& explorer) noexcept {
        return readSurfaceExplorerGroundElevationMeters(explorer, testEarthRadiusMeters, &overhangRelief) +
               explorer.altitudeMeters;
    };

    // 1. Walk underneath the 3D overhang without popping onto the upper caprock roof.
    SurfaceExplorer underWalker = baseExplorer;
    underWalker.flying = false;
    underWalker.chartMeters = overhang.chartMeters;
    underWalker.yawRadians = std::numbers::pi - underWalker.terrainChartYawOffsetRadians.value_or(0.0);
    const double initialGroundMeters =
        readSurfaceExplorerGroundElevationMeters(underWalker, testEarthRadiusMeters, &overhangRelief);
    underWalker.altitudeMeters = (overhang.lowerFloorMeters + 0.08) - initialGroundMeters;
    underWalker.grounded = false;

    for (int frameIndex = 0; frameIndex < 25; ++frameIndex) {
        advanceSurfaceExplorer(collision, underWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &overhangRelief);
    }
    const double settledLowerFeetMeters = readFeetElevation(underWalker);
    if (!collision.hasActiveVolumetricTerrainCollision() || !underWalker.grounded ||
        settledLowerFeetMeters >= overhang.ceilingMeters - surfacePlayerHeightMeters + 0.10) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: lower ledge settle failed (active=%d grounded=%d feet=%.3f "
                     "floor=%.3f ceiling=%.3f top=%.3f)\n",
                     static_cast<int>(collision.hasActiveVolumetricTerrainCollision()),
                     static_cast<int>(underWalker.grounded), settledLowerFeetMeters, overhang.lowerFloorMeters,
                     overhang.ceilingMeters, overhang.upperCaprockTopMeters);
        return false;
    }

    const glm::dvec2 walkStartChartMeters = underWalker.chartMeters;
    double maximumWalkFeetMeters = settledLowerFeetMeters;
    for (int frameIndex = 0; frameIndex < 24; ++frameIndex) {
        SurfaceMotion forwardMotion{};
        forwardMotion.forward = 1.0;
        advanceSurfaceExplorer(collision, underWalker, forwardMotion, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &overhangRelief);
        maximumWalkFeetMeters = std::max(maximumWalkFeetMeters, readFeetElevation(underWalker));
    }
    const double walkedDistanceMeters = glm::length(underWalker.chartMeters - walkStartChartMeters);
    if (!(walkedDistanceMeters > 0.25) || maximumWalkFeetMeters >= overhang.upperCaprockTopMeters - 0.50) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: walk under overhang failed (travel=%.3f maxFeet=%.3f top=%.3f)\n",
                     walkedDistanceMeters, maximumWalkFeetMeters, overhang.upperCaprockTopMeters);
        return false;
    }

    // 2. Jump upward underneath the overhang and verify ceiling contact blocks the character.
    SurfaceExplorer jumper = baseExplorer;
    jumper.flying = false;
    jumper.chartMeters = overhang.chartMeters;
    jumper.altitudeMeters = (overhang.lowerFloorMeters + 0.05) - initialGroundMeters;
    for (int frameIndex = 0; frameIndex < 20; ++frameIndex) {
        advanceSurfaceExplorer(collision, jumper, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &overhangRelief);
    }
    const double jumpStartFeetMeters = readFeetElevation(jumper);
    bool observedCeilingHit = false;
    double jumpPeakFeetMeters = jumpStartFeetMeters;
    glm::dvec3 probeFeet{jumper.chartMeters.x, jumpStartFeetMeters, jumper.chartMeters.y};
    double probeVerticalSpeed = jumpMetersPerSecond;
    for (int stepIndex = 0; stepIndex < 30; ++stepIndex) {
        const SurfacePlayerCollisionResult jumpStep =
            collision.move(jumper, &overhangRelief, testEarthRadiusMeters, probeFeet, {0.0, 0.0, 0.0}, 0.0,
                           probeVerticalSpeed, stepIndex == 0, 9.81, frameSeconds);
        probeFeet = jumpStep.feetMeters;
        probeVerticalSpeed = jumpStep.verticalMetersPerSecond;
        jumpPeakFeetMeters = std::max(jumpPeakFeetMeters, probeFeet.y);
        observedCeilingHit = observedCeilingHit || jumpStep.hitCeiling;
    }
    const double peakHeadElevationMeters = jumpPeakFeetMeters + static_cast<double>(surfacePlayerHeightMeters);
    if (!observedCeilingHit || peakHeadElevationMeters > overhang.ceilingMeters + 0.12) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: overhang ceiling did not block jump (hitCeiling=%d peakHead=%.3f "
                     "ceiling=%.3f startFeet=%.3f)\n",
                     static_cast<int>(observedCeilingHit), peakHeadElevationMeters, overhang.ceilingMeters,
                     jumpStartFeetMeters);
        return false;
    }

    // 3. Standing on top of the upper overhang caprock matches the 3D brick mesh within < 0.05 m.
    const glm::dvec2 caprockBenchChartMeters{overhang.chartMeters.x + 0.50, overhang.chartMeters.y};
    const double initialBrickTopMeters =
        readExactBrickMeshTopElevationMeters(baseExplorer, *basePlanetary, caprockBenchChartMeters,
                                             static_cast<double>(surfacePlayerRadiusMeters), &overhangRelief);
    SurfaceExplorer topWalker = baseExplorer;
    topWalker.flying = false;
    topWalker.chartMeters = caprockBenchChartMeters;
    const double caprockGroundMeters =
        readSurfaceExplorerGroundElevationMeters(topWalker, testEarthRadiusMeters, &overhangRelief);
    topWalker.altitudeMeters = (initialBrickTopMeters + 0.20) - caprockGroundMeters;
    for (int frameIndex = 0; frameIndex < 40; ++frameIndex) {
        advanceSurfaceExplorer(collision, topWalker, SurfaceMotion{}, testEarthRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, frameSeconds, &overhangRelief);
    }
    const double exactBrickTopMeters =
        readExactBrickMeshTopElevationMeters(baseExplorer, *basePlanetary, topWalker.chartMeters,
                                             static_cast<double>(surfacePlayerRadiusMeters), &overhangRelief);
    const double settledTopFeetMeters = readFeetElevation(topWalker);
    const double topMeshDiscrepancyMeters = std::abs(settledTopFeetMeters - exactBrickTopMeters);
    if (!std::isfinite(exactBrickTopMeters) || !topWalker.grounded || !(topMeshDiscrepancyMeters < 0.05)) {
        std::fprintf(stderr,
                     "[FAIL] VolumetricCollision: upper caprock support mismatch (grounded=%d feet=%.4f mesh=%.4f "
                     "error=%.4f)\n",
                     static_cast<int>(topWalker.grounded), settledTopFeetMeters, exactBrickTopMeters,
                     topMeshDiscrepancyMeters);
        return false;
    }

    // 4. FLY mode stays pure god-fly free flight with zero Jolt collision blocking.
    SurfaceExplorer flyer = baseExplorer;
    flyer.flying = true;
    flyer.chartMeters = overhang.chartMeters;
    const std::uint64_t rebuildsBeforeFlight = collision.terrainRebuildCount();
    const glm::dvec3 startFlightFeet{overhang.chartMeters.x, overhang.ceilingMeters + 0.10, overhang.chartMeters.y};
    const SurfacePlayerCollisionResult flightMove = collision.move(
        flyer, &overhangRelief, testEarthRadiusMeters, startFlightFeet, {12.0, 0.0, 0.0}, 0.0, 0.0, false, 9.81, 0.25);
    if (collision.hasActiveVolumetricTerrainCollision() || collision.terrainRebuildCount() != rebuildsBeforeFlight ||
        flightMove.onGround || std::abs(flightMove.feetMeters.x - (startFlightFeet.x + 3.0)) > 1.0e-6) {
        std::fprintf(stderr, "[FAIL] VolumetricCollision: FLY mode was blocked or triggered Jolt collision rebuild\n");
        return false;
    }

    double boundaryCrossMilliseconds = 0.0;
    if (!verifyVolumetricCachingAndFallbackParity(collision, baseExplorer, boundaryCrossMilliseconds)) {
        return false;
    }

    std::printf("[volumetric-collision] PASS cavity=%.2fm lowerFeet=%.3f walk=%.2fm jumpPeakHead=%.3f(ceiling=%.3f "
                "hitCeiling=%d) caprockError=%.4fm boundaryCross=%.2fms flyFree=ok fallback=ok\n",
                overhang.ceilingMeters - overhang.lowerFloorMeters, settledLowerFeetMeters, walkedDistanceMeters,
                peakHeadElevationMeters, overhang.ceilingMeters, static_cast<int>(observedCeilingHit),
                topMeshDiscrepancyMeters, boundaryCrossMilliseconds);
    return true;
}

} // namespace derivean::engine::test::volumetricCollision
