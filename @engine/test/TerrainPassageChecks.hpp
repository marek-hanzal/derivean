#pragma once

#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::test {

inline bool verifyTerrainPassageSide(const surfaceExplorer::SurfaceRelief& relief, double radiusMeters,
                                     double gravityMetersPerSecondSquared, double side) {
    using namespace surfaceExplorer;
    using namespace simulation::time;
    constexpr double floorMeters = -9.;
    static_assert(surfacePlayerClearanceMeters > 1.5 && surfacePlayerClearanceMeters < 1.875);
    // The inclined underside leaves 8 * (4 - |x|) / 3 metres of space. The last two
    // columns straddling |x| = 3.375 admit and reject the standing cylinder respectively.
    const auto checkOpening = [&](double distanceMeters, double expectedHeightMeters) {
        const double transverse = side * distanceMeters / radiusMeters;
        const auto column =
            sampleSurfaceVoxelColumn(relief, {0., std::sqrt(1. - transverse * transverse), -transverse});
        const double floor = column.floorLayer * surfaceVoxelHeightMeters;
        const double height = column.ceilingLayer * surfaceVoxelHeightMeters - floor;
        if (hasSurfaceGap(column) && floor == floorMeters && height == expectedHeightMeters &&
            column.topLayer > column.ceilingLayer) {
            return true;
        }
        std::fprintf(stderr, "Rift at %.6g m: floor %.6g m, opening %.6g m, expected %.6g m and %.6g m\n",
                     side * distanceMeters, floor, height, floorMeters, expectedHeightMeters);
        return false;
    };
    if (!checkOpening(2.5, 4.) || !checkOpening(3.0625, 2.5) || !checkOpening(3.3125, 1.875) ||
        !checkOpening(3.4375, 1.5)) {
        return false;
    }

    SurfacePlayerCollision collision;
    SurfaceMotionTimeline timeline;
    auto explorer = placeSurfaceExplorer({0., 1., 0.});
    explorer.chartMeters.y = side * 491.5;
    settleSurfaceLanding(explorer, radiusMeters, relief);

    constexpr double stepSeconds = 1. / 128.;
    constexpr double bodyReachMeters = surfacePlayerRadiusMeters + surfacePlayerSkinMeters;
    constexpr glm::dvec2 limitMeters{3.375 - bodyReachMeters, 500. - bodyReachMeters};
    // After 76 lateral steps the centre is at |x| = 2.73125. The head reaches
    // the column centred at 3.0625, well before the centre column would stop a jump.
    constexpr double jumpLimitMeters = 2.5 - surfacePlayerClearanceMeters;
    const auto drive = [&](SurfaceMotion motion, unsigned steps) {
        if (!queueSurfaceMotion(timeline, {timeline.confirmed, motion})) {
            std::fputs("Rift controls rejected\n", stderr);
            return false;
        }
        const auto start = explorer.chartMeters;
        const glm::dvec2 direction{motion.lateral, -motion.forward};
        double peakMeters = 0.;
        for (unsigned step = 1; step <= steps; ++step) {
            const auto target = advanceSimulationClock(timeline.confirmed, stepSeconds);
            if (wakeSurfaceMotion(timeline, explorer, collision, {target, 1}, radiusMeters,
                                  gravityMetersPerSecondSquared, 100000., &relief) != SimulationProgress::CaughtUp ||
                !areSimulationClocksEqual(timeline.confirmed, target)) {
                std::fprintf(stderr, "Rift side %.0f: motion failed at step %u\n", side, step);
                return false;
            }
            const auto expected =
                glm::clamp(start + direction * (walkMetersPerSecond * step * stepSeconds), -limitMeters, limitMeters);
            const auto position = explorer.chartMeters;
            const double ground = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
            const auto eye = readSurfaceExplorerView(explorer, radiusMeters, &relief).eyeMeters;
            const auto radial = glm::normalize(glm::dvec3{position.x, radiusMeters, position.y});
            const auto expectedEye = radial * (radiusMeters + floorMeters + explorer.altitudeMeters + eyeHeightMeters) -
                                     glm::dvec3{0., radiusMeters, 0.};
            // Allow one skin for sliding on a floor. A solid face may only be penetrated
            // within the contact tolerance, also used to check the camera and jump apex.
            constexpr double toleranceMeters = surfacePlayerContactToleranceMeters;
            const bool walking = explorer.altitudeMeters == 0. && explorer.radialVelocityMetersPerSecond == 0.;
            if (!(glm::length(position - expected) <= surfacePlayerSkinMeters &&
                  std::abs(position.x) <= limitMeters.x + toleranceMeters &&
                  std::abs(position.y) <= limitMeters.y + toleranceMeters && ground == floorMeters &&
                  explorer.altitudeMeters >= 0. &&
                  explorer.insideSurfaceGap == (position.x < -1. || position.x >= 1.) &&
                  glm::length(eye - expectedEye) <= toleranceMeters && (motion.jump || walking))) {
                std::fprintf(stderr,
                             "Rift step %u from (%.6g, %.6g) m: got (%.9g, %.9g), expected (%.9g, %.9g) m, "
                             "floor %.9g (expected %.6g) m, altitude %.9g m, vertical speed %.9g m/s, "
                             "inside gap %d, eye error %.9g m\n",
                             step, start.x, start.y, position.x, position.y, expected.x, expected.y, ground,
                             floorMeters, explorer.altitudeMeters, explorer.radialVelocityMetersPerSecond,
                             explorer.insideSurfaceGap, glm::length(eye - expectedEye));
                return false;
            }
            peakMeters = std::max(peakMeters, explorer.altitudeMeters);
            if (motion.jump && step == 32 && !(explorer.radialVelocityMetersPerSecond < 0.)) {
                std::fprintf(stderr, "Rift at %.9g m: expected descent by 0.25 s, got %.9g m/s\n", position.x,
                             explorer.radialVelocityMetersPerSecond);
                return false;
            }
        }
        if (motion.jump && (std::abs(peakMeters - jumpLimitMeters) > surfacePlayerContactToleranceMeters ||
                            explorer.altitudeMeters != 0. || explorer.radialVelocityMetersPerSecond != 0.)) {
            std::fprintf(stderr, "Rift at %.9g m: jump %.9g m, expected %.9g m, landed at %.9g m with %.9g m/s\n",
                         start.x, peakMeters, jumpLimitMeters, explorer.altitudeMeters,
                         explorer.radialVelocityMetersPerSecond);
            return false;
        }
        return true;
    };

    // The closed end is on a tile join. Keep walking into it past the unimpeded arrival time.
    // Walk in from the open slot, jump, pass the 492, 494, 496 and 498 m tile joins
    // in both directions, push into the narrowing gap, then return to the open slot.
    return drive({.lateral = side}, 76) && drive({.jump = true}, 128) && drive({.forward = -side}, 256) &&
           drive({.forward = side}, 256) && drive({.lateral = side}, 48) && drive({.lateral = -side}, 85);
}

inline bool verifyLevelTileTravel(const surfaceExplorer::SurfaceRelief& terrain, double radiusMeters,
                                  double gravityMetersPerSecondSquared) {
    using namespace surfaceExplorer;
    SurfacePlayerCollision collision;
    const auto walk = [&](const SurfaceRelief& relief, glm::dvec2 start, double groundMeters, double yawRadians,
                          glm::dvec2 direction, unsigned steps) {
        auto explorer = placeSurfaceExplorer({0., 1., 0.});
        explorer.chartMeters = start;
        explorer.yawRadians = yawRadians;
        explorer.pitchRadians = 0.;
        settleSurfaceLanding(explorer, radiusMeters, relief);
        constexpr double seconds = 1. / 128.;
        for (unsigned step = 1; step <= steps; ++step) {
            advanceSurfaceExplorer(collision, explorer, {.forward = 1.}, radiusMeters, gravityMetersPerSecondSquared,
                                   100000., seconds, &relief);
            // Convert tangent chart travel to the occupied radius. At these sites the remaining
            // projection error is below a micrometre. A flat join must stay within one contact tolerance.
            const auto travel = (explorer.chartMeters - start) * (1. + groundMeters / radiusMeters);
            const auto expected = direction * (walkMetersPerSecond * step * seconds);
            const double ground = readSurfaceExplorerGroundElevationMeters(explorer, radiusMeters, &relief);
            if (!(glm::length(travel - expected) <= surfacePlayerContactToleranceMeters && ground == groundMeters &&
                  explorer.altitudeMeters == 0. && explorer.radialVelocityMetersPerSecond == 0.)) {
                std::fprintf(stderr,
                             "Level travel from (%g, %g) m step %u: got (%.9g, %.9g) m, expected (%.9g, %.9g) m, "
                             "ground %g m (expected %g m), altitude %g m, vertical speed %g m/s\n",
                             start.x, start.y, step, travel.x, travel.y, expected.x, expected.y, ground, groundMeters,
                             explorer.altitudeMeters, explorer.radialVelocityMetersPerSecond);
                return false;
            }
        }
        return true;
    };

    // The 1 s eastward walk at the measured ground elevation of seed 42, cell 2681.
    const SurfaceRelief flat{.reference = makeSurfaceVoxelColumn(34.125)};
    // Outside the closed end, the tile bordering the rift has a mixed halo. At 502 m
    // its level floor meets a uniform tile. Cross that join in both directions.
    return walk(flat, {0., 0.}, 34.125, std::numbers::pi / 2., {1., 0.}, 128) &&
           walk(terrain, {2.75, 501.}, 0., std::numbers::pi, {0., 1.}, 64) &&
           walk(terrain, {2.75, 503.}, 0., 0., {0., -1.}, 64);
}

inline bool verifyTerrainPassage(double radiusMeters, double gravityMetersPerSecondSquared) {
    using namespace surfaceExplorer;
    const auto grid =
        world::buildWorldGrid(5, std::array{radiusMeters / 2., radiusMeters, radiusMeters + 100.}, radiusMeters);
    if (!grid) {
        std::fputs("Rift grid construction failed\n", stderr);
        return false;
    }
    const world::MaterialFrame frame{{0., radiusMeters, 0.}, {{{0., 0., -1.}, {-1., 0., 0.}, {0., 1., 0.}}}};
    const world::TerrainRift rift{17, frame, 500., 1., 4., 8., 1., 12.};
    const std::vector<double> displacementsMeters(grid->totalCellCount);
    SurfaceRelief relief;
    auto& planetary = relief.planetaryCells.emplace(buildPlanetarySurfaceRelief(grid, displacementsMeters));
    planetary.terrain = world::buildTerrain(*grid, displacementsMeters, {rift});
    if (!planetary.terrain) {
        std::fputs("Rift terrain construction failed\n", stderr);
        return false;
    }
    planetary.minimumTopLayer = makeSurfaceVoxelColumn(planetary.terrain->minimumHeightMeters).topLayer;
    planetary.maximumTopLayer = makeSurfaceVoxelColumn(planetary.terrain->maximumHeightMeters).topLayer;
    planetary.isUniformElevation = false;
    return verifyLevelTileTravel(relief, radiusMeters, gravityMetersPerSecondSquared) &&
           verifyTerrainPassageSide(relief, radiusMeters, gravityMetersPerSecondSquared, -1.) &&
           verifyTerrainPassageSide(relief, radiusMeters, gravityMetersPerSecondSquared, 1.);
}

} // namespace derivean::engine::test
