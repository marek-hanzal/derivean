// Cohesive surface aim-teleport verification suite (285 lines): covers open-sky miss, distant hill landing, mountain
// flight altitude preservation, high-atmosphere straight-down landings, long-range reanchoring, ocean/rock-pillar
// safety, and 60-degree steep-cliff walking footprint clearance.
#include "surface-explorer/SurfaceAimTeleportTests.hpp"

#include "surface-chart/fn/TerrainChart.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/ApplySurfaceAimTeleport.hpp"
#include "surface-explorer/fn/InternalSurfaceSupportHelpers.hpp"
#include "surface-explorer/fn/ResolveSurfaceAimTeleport.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationPotential.hpp"
#include "surface-rock-formations/fn/EvaluateRockFormationSignedDistance.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::engine::test {
namespace {

using namespace derivean::engine::surfaceExplorer;
constexpr double degreesToRadians = std::numbers::pi / 180.0;
constexpr double earthRadiusMeters = defaultPlanetReferenceRadiusMeters;

[[nodiscard]] SurfaceRelief makeSlopedRelief(double radiusMeters, double baseElevationMeters,
                                             double peakElevationMeters) {
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, radiusMeters);
    std::vector<double> elevations(grid->totalCellCount, baseElevationMeters);
    if (peakElevationMeters != baseElevationMeters) {
        for (std::size_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
            elevations[cellIndex] =
                baseElevationMeters + (peakElevationMeters - baseElevationMeters) *
                                          std::max(0.0, grid->cellDirections[cellIndex].coordinateX);
        }
    }
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, radiusMeters, elevations, {}, {}, true));
    return SurfaceRelief{.planetaryCells = std::move(planetary), .baseRevision = 1U, .revision = 1U};
}

[[nodiscard]] bool verifySandstonePillarClearance() {
    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, earthRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    auto planetary = std::make_shared<PlanetarySurfaceRelief>(
        buildPlanetarySurfaceRelief(grid, earthRadiusMeters, std::vector<double>(cellCount, 120.0), {}, {}, true));
    planetary->planetSeed = 4242U;
    planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 286.0f);
    planetary->cellPlasticDamages.assign(cellCount, 0.45f);
    planetary->hasPlasticDamage = true;
    auto& fields = planetary->processFields;
    fields.valid = fields.hasActiveMultiscaleLandforms = fields.hasAtmosphere = true;
    fields.deformation.signedConvergencePerSecond.assign(cellCount, 0.0f);
    fields.deformation.felsicSilicateFraction.assign(cellCount, 0.72f);
    fields.deformation.crustalThicknessMeters.assign(cellCount, 35'000.0f);
    fields.deformation.maximumIncidentEdgeDamage.assign(cellCount, 0.45f);
    fields.deformation.topographicGradientEast.assign(cellCount, 0.03f);
    fields.deformation.principalStrikeEast.assign(cellCount, 1.0f);
    fields.cellCoarseSiliciclasticThicknessMeters.assign(cellCount, 180.0f);
    fields.cellFineSiliciclasticThicknessMeters.assign(cellCount, 10.0f);
    fields.cellSedimentLithificationFraction.assign(cellCount, 0.90f);
    fields.cellTopographicReliefSlope.assign(cellCount, 0.03f);
    fields.drainage.grossPrecipitationMetersPerSecond.assign(cellCount, 2.0e-8f);
    const SurfaceRelief relief{.planetaryCells = planetary, .baseRevision = 1U, .revision = 1U};

    SurfaceExplorer probe = placeSurfaceExplorer(glm::normalize(glm::dvec3{0.60, 0.48, 0.64}));
    static_cast<void>(alignTerrainChart(probe, earthRadiusMeters));
    std::uint32_t hint = invalidDelaunayTriangleHint;
    for (int southStep = 0; southStep < 10; ++southStep) {
        for (int eastStep = 0; eastStep < 10; ++eastStep) {
            const glm::dvec2 chartPoint = probe.chartMeters + glm::dvec2{static_cast<double>(eastStep) * 1.4,
                                                                         static_cast<double>(southStep) * 1.4};
            const glm::dvec3 direction = glm::normalize(surfaceDirectionToWorld(
                probe, {chartPoint.x / earthRadiusMeters, 1.0, chartPoint.y / earthRadiusMeters}));
            const double floorMeters = sampleSurfaceReliefElevationMeters(relief, direction);
            const auto weights = surfaceRockFormations::sampleRockFormationProvinceAtChartPoint(
                probe, *planetary, earthRadiusMeters, chartPoint, hint);
            const glm::dvec2 strikeAxis = surfaceRockFormations::projectStrikeDirectionToChartBasis(
                probe, earthRadiusMeters, chartPoint, direction, weights.strikeEast, weights.strikeNorth);
            const double pillarTop = surfaceRockFormations::evaluateRockFormationTopEnvelopeMeters(
                chartPoint, floorMeters, weights, strikeAxis, planetary->planetSeed);
            if (pillarTop > floorMeters + 5.0) {
                SurfaceExplorer aimer = relocateSurfaceAimExplorer(probe, direction, earthRadiusMeters, &relief, false);
                aimer.flying = true;
                aimer.altitudeMeters = 25.0;
                aimer.pitchRadians = -89.0 * degreesToRadians;
                const auto destination = resolveSurfaceAimTeleport(aimer, &relief, earthRadiusMeters);
                return destination.has_value() && destination->hitSupportElevationMeters >= pillarTop - 0.5;
            }
        }
    }
    return false;
}

[[nodiscard]] SurfaceExplorer makeAlignedFlyer(glm::dvec3 unitDirection, double radiusMeters, double altitudeMeters,
                                               double yawRadians, double pitchDegrees) noexcept {
    SurfaceExplorer explorer = placeSurfaceExplorer(unitDirection);
    static_cast<void>(alignTerrainChart(explorer, radiusMeters));
    explorer.flying = true;
    explorer.altitudeMeters = altitudeMeters;
    explorer.yawRadians = yawRadians;
    explorer.pitchRadians = pitchDegrees * degreesToRadians;
    return explorer;
}

[[nodiscard]] glm::dvec3 readHorizontalHeadingWorld(const SurfaceExplorer& explorer, double radiusMeters,
                                                    const SurfaceRelief& relief) noexcept {
    const SurfaceExplorerView view = readSurfaceExplorerView(explorer, radiusMeters, &relief);
    const glm::dvec3 tangentLook = glm::normalize(view.look - glm::dot(view.look, view.radialUp) * view.radialUp);
    return glm::normalize(surfaceDirectionToWorld(explorer, tangentLook));
}

} // namespace

bool checkSurfaceAimTeleport() {
    const SurfaceRelief earthFlatRelief = makeSlopedRelief(earthRadiusMeters, 100.0, 100.0);

    // 1. Looking up at open sky (from ground and from high atmosphere) returns std::nullopt.
    SurfaceExplorer skyObserver = placeSurfaceExplorer({0.0, 0.0, 1.0});
    settleSurfaceLanding(skyObserver, earthRadiusMeters, earthFlatRelief);
    skyObserver.pitchRadians = 25.0 * degreesToRadians;
    if (resolveSurfaceAimTeleport(skyObserver, &earthFlatRelief, earthRadiusMeters).has_value()) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: open sky unexpectedly hit\n");
        return false;
    }
    skyObserver.flying = true;
    skyObserver.altitudeMeters = 30'000.0;
    skyObserver.pitchRadians = 10.0 * degreesToRadians;
    if (resolveSurfaceAimTeleport(skyObserver, &earthFlatRelief, earthRadiusMeters).has_value()) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: high-atmosphere sky ray unexpectedly hit\n");
        return false;
    }

    // 2. Walking looking down at a distant hill lands at hitSupport + 0.35 m and Jolt catches cleanly.
    constexpr double mountainPlanetRadiusMeters = 50'000.0;
    const SurfaceRelief hillRelief = makeSlopedRelief(mountainPlanetRadiusMeters, 100.0, 12'000.0);
    SurfaceExplorer walker = placeSurfaceExplorer(glm::normalize(glm::dvec3{0.08, 0.0, 1.0}));
    settleSurfaceLanding(walker, mountainPlanetRadiusMeters, hillRelief);
    walker.flying = false;
    walker.yawRadians = -0.5 * std::numbers::pi;
    walker.pitchRadians = -18.0 * degreesToRadians;
    const auto walkDestination = resolveSurfaceAimTeleport(walker, &hillRelief, mountainPlanetRadiusMeters);
    if (!walkDestination ||
        std::abs(walkDestination->targetFeetElevationMeters - (walkDestination->hitSupportElevationMeters + 0.35)) >
            1.0e-5 ||
        !(walkDestination->rayHitDistanceMeters > 10.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: walking distant hill resolution failed\n");
        return false;
    }
    SurfaceExplorer landedWalker =
        applySurfaceAimTeleport(walker, *walkDestination, mountainPlanetRadiusMeters, &hillRelief);
    if (landedWalker.flying || landedWalker.grounded || landedWalker.radialVelocityMetersPerSecond != 0.0 ||
        glm::length(landedWalker.horizontalVelocityMetersPerSecond) != 0.0) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: walking teleport post-state invalid\n");
        return false;
    }
    SurfacePlayerCollision collision{};
    for (int frameIndex = 0; frameIndex < 45; ++frameIndex) {
        advanceSurfaceExplorer(collision, landedWalker, SurfaceMotion{}, mountainPlanetRadiusMeters, 9.81,
                               maximumSurfaceAltitudeMeters, 1.0 / 60.0, &hillRelief);
    }
    const double settledGroundMeters =
        readSurfaceExplorerGroundElevationMeters(landedWalker, mountainPlanetRadiusMeters, &hillRelief);
    if (!landedWalker.grounded || (settledGroundMeters + landedWalker.altitudeMeters) < settledGroundMeters - 0.05) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: Jolt failed to catch walker cleanly\n");
        return false;
    }

    // 3. Flying (Alt = 120 m) looking slightly down (-12 deg) toward a higher mountain peak preserves >= 100 m AGL.
    const SurfaceExplorer mountainFlyer =
        makeAlignedFlyer({0.0, 0.0, 1.0}, mountainPlanetRadiusMeters, 120.0, 0.5 * std::numbers::pi, -12.0);
    const double startingGroundMeters =
        readSurfaceExplorerGroundElevationMeters(mountainFlyer, mountainPlanetRadiusMeters, &hillRelief);
    const auto mountainDestination = resolveSurfaceAimTeleport(mountainFlyer, &hillRelief, mountainPlanetRadiusMeters);
    if (!mountainDestination || !(mountainDestination->hitSupportElevationMeters > startingGroundMeters + 40.0) ||
        !(mountainDestination->targetAltitudeMeters >= 100.0) ||
        !(mountainDestination->targetFeetElevationMeters >= mountainDestination->hitSupportElevationMeters + 100.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: mountain flight preservation failed\n");
        return false;
    }

    // 4. High atmosphere (Alt = 25,000 m and 80,000 m) looking straight down (-88 deg) lands cleanly low above surface.
    SurfaceExplorer stratosphereFlyer = makeAlignedFlyer({0.0, 0.0, 1.0}, earthRadiusMeters, 25'000.0, 0.0, -88.0);
    const auto highAtmosphereHit = resolveSurfaceAimTeleport(stratosphereFlyer, &earthFlatRelief, earthRadiusMeters);
    stratosphereFlyer.altitudeMeters = 80'000.0;
    const auto exosphereHit = resolveSurfaceAimTeleport(stratosphereFlyer, &earthFlatRelief, earthRadiusMeters);
    if (!highAtmosphereHit || !(highAtmosphereHit->targetAltitudeMeters >= 4.0) ||
        !(highAtmosphereHit->targetAltitudeMeters <= 40.0) || !exosphereHit ||
        !(exosphereHit->targetAltitudeMeters >= 4.0) || !(exosphereHit->targetAltitudeMeters <= 40.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: high-atmosphere straight-down landing failed\n");
        return false;
    }

    // 5. Long-range teleport (> 5 km) triggers clean reanchor with preserved heading and valid elevation.
    const SurfaceExplorer longRangeFlyer = makeAlignedFlyer({0.0, 0.0, 1.0}, earthRadiusMeters, 2'500.0, 0.72, -15.0);
    const glm::dvec3 beforeHeadingWorld =
        readHorizontalHeadingWorld(longRangeFlyer, earthRadiusMeters, earthFlatRelief);
    const auto longRangeDestination = resolveSurfaceAimTeleport(longRangeFlyer, &earthFlatRelief, earthRadiusMeters);
    if (!longRangeDestination || !longRangeDestination->requiresLongRangeReanchor ||
        !(longRangeDestination->rayHitDistanceMeters > 5'000.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: long-range reanchor detection failed\n");
        return false;
    }
    const SurfaceExplorer relocatedFlyer =
        applySurfaceAimTeleport(longRangeFlyer, *longRangeDestination, earthRadiusMeters, &earthFlatRelief);
    const glm::dvec3 afterHeadingWorld = readHorizontalHeadingWorld(relocatedFlyer, earthRadiusMeters, earthFlatRelief);
    const double relocatedGroundMeters =
        readSurfaceExplorerGroundElevationMeters(relocatedFlyer, earthRadiusMeters, &earthFlatRelief);
    if (!relocatedFlyer.flying || !hasActiveAbsoluteFlightElevation(relocatedFlyer) ||
        std::abs(relocatedFlyer.pitchRadians - longRangeFlyer.pitchRadians) > 1.0e-12 ||
        !(glm::dot(beforeHeadingWorld, afterHeadingWorld) > 0.999) ||
        !(relocatedFlyer.absoluteFlightElevationMeters >= relocatedGroundMeters + 4.0)) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: long-range reanchor corrupted heading/elevation\n");
        return false;
    }

    // 6. Deep ocean water-surface safety + active sandstone rock pillar top-envelope safety.
    const auto oceanGrid =
        world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(2U, earthRadiusMeters);
    auto oceanPlanetary = std::make_shared<PlanetarySurfaceRelief>(buildPlanetarySurfaceRelief(
        oceanGrid, earthRadiusMeters, std::vector<double>(oceanGrid->totalCellCount, -2'500.0), {}, {}, true));
    oceanPlanetary->hasAuthoritativeSurfaceWater = true;
    oceanPlanetary->hydrosphere.cellWaterDepthMeters.assign(oceanGrid->totalCellCount, 2'500.0f);
    oceanPlanetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(oceanGrid->totalCellCount, 0.0);
    refreshPlanetarySurfaceReliefBounds(*oceanPlanetary);
    const SurfaceRelief oceanRelief{.planetaryCells = oceanPlanetary, .baseRevision = 1U, .revision = 1U};
    const SurfaceExplorer oceanFlyer = makeAlignedFlyer({0.0, 0.0, 1.0}, earthRadiusMeters, 500.0, 0.0, -45.0);
    const auto oceanDestination = resolveSurfaceAimTeleport(oceanFlyer, &oceanRelief, earthRadiusMeters);
    if (!oceanDestination || !(oceanDestination->hitSupportElevationMeters >= -0.05) ||
        !(oceanDestination->targetFeetElevationMeters >= 4.0) || !verifySandstonePillarClearance()) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: ocean/rock-pillar clearance failed\n");
        return false;
    }

    // 7. Steep 60-degree cliff walking aim-teleport must clear the full cylinder footprint by >= 0.35 m.
    constexpr double steepCliffRadiusMeters = 5'000.0;
    const SurfaceRelief steepCliffRelief = makeSlopedRelief(steepCliffRadiusMeters, 100.0, 9'000.0);
    SurfaceExplorer steepWalker = placeSurfaceExplorer(glm::normalize(glm::dvec3{0.08, 0.0, 1.0}));
    settleSurfaceLanding(steepWalker, steepCliffRadiusMeters, steepCliffRelief);
    steepWalker.flying = false;
    steepWalker.yawRadians = 0.5 * std::numbers::pi;
    steepWalker.pitchRadians = 20.0 * degreesToRadians;
    const auto steepCliffDestination =
        resolveSurfaceAimTeleport(steepWalker, &steepCliffRelief, steepCliffRadiusMeters);
    if (!steepCliffDestination) {
        std::fprintf(stderr, "[FAIL] SurfaceAimTeleportTests: 60-degree steep cliff ray missed\n");
        return false;
    }
    const SurfaceExplorer steepDestinationExplorer =
        relocateSurfaceAimExplorer(steepWalker, steepCliffDestination->unitDirection, steepCliffRadiusMeters,
                                   &steepCliffRelief, steepCliffDestination->requiresLongRangeReanchor);
    const double steepFootprintMaximumMeters = detail::computeContinuousFootprintMaximumElevationMeters(
        steepDestinationExplorer, steepCliffRadiusMeters, steepCliffRelief);
    const double steepCenterGroundMeters =
        readSurfaceExplorerGroundElevationMeters(steepDestinationExplorer, steepCliffRadiusMeters, &steepCliffRelief);
    if (!(steepFootprintMaximumMeters > steepCenterGroundMeters + 0.45) ||
        !(steepCliffDestination->targetFeetElevationMeters >= steepFootprintMaximumMeters + 0.35 - 1.0e-5)) {
        std::fprintf(stderr,
                     "[FAIL] SurfaceAimTeleportTests: steep cliff footprint penetration (center=%.3f footprintMax=%.3f "
                     "targetFeet=%.3f)\n",
                     steepCenterGroundMeters, steepFootprintMaximumMeters,
                     steepCliffDestination->targetFeetElevationMeters);
        return false;
    }

    std::printf("[surface-aim-teleport] PASS skyMiss=ok walkHill=%.1fm(d=%.1fm) mountainFlyAlt=%.1fm "
                "highAtmoAlt=%.1fm longRangeDist=%.1fm oceanSupport=%.2fm steepFootprintDelta=%.2fm rockPillar=ok\n",
                walkDestination->hitSupportElevationMeters, walkDestination->rayHitDistanceMeters,
                mountainDestination->targetAltitudeMeters, highAtmosphereHit->targetAltitudeMeters,
                longRangeDestination->rayHitDistanceMeters, oceanDestination->hitSupportElevationMeters,
                steepFootprintMaximumMeters - steepCenterGroundMeters);
    return true;
}

} // namespace derivean::engine::test
