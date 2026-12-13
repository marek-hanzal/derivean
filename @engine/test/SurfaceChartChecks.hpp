#pragma once

#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-motion/fn/AdvanceSurfaceMotion.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <stdexcept>
#include <utility>
#include <vector>

namespace derivean::engine::test::surfaceChart {

using namespace surfaceExplorer;
constexpr double radius = simulation::planet::planetReferenceRadiusMeters;
// Allow a few binary64 ulps at the planet radius for rotations and normalizations.
constexpr double positionToleranceMeters = 1.e-8;
constexpr double directionTolerance = 1.e-12;

inline glm::dvec3 geographic(double latitude, double longitude) {
    const auto point = simulation::sphere::computeDirectionFromGeographicDegrees(latitude, longitude);
    return {point.coordinateX, point.coordinateY, point.coordinateZ};
}

inline glm::dvec3 look(const SurfaceExplorer& explorer) {
    return surfaceDirectionToWorld(explorer, readSurfaceExplorerView(explorer, radius).look);
}

inline SurfaceRelief terrain(std::vector<world::TerrainRift> rifts = {}) {
    const auto grid = world::buildWorldGrid(4, std::array{radius * .5, radius, radius + 100.}, radius);
    if (!grid) {
        throw std::runtime_error("Cannot build chart test grid");
    }
    auto planetary = buildPlanetarySurfaceRelief(grid);
    planetary.terrain = world::buildTerrain(*grid, {}, std::move(rifts));
    if (!planetary.terrain) {
        throw std::runtime_error("Cannot build chart test terrain");
    }
    refreshPlanetarySurfaceReliefBounds(planetary);
    return {.planetaryCells = std::move(planetary)};
}

inline bool sameColumn(const SurfaceExplorer& explorer, const SurfaceExplorer& expected, glm::dvec3 target) {
    const double positionError = radius * glm::distance(surfaceExplorerDirection(explorer, radius), target);
    const auto sampleError =
        radius * glm::distance(surfaceGroundDirection(explorer, radius), surfaceGroundDirection(expected, radius));
    if (positionError <= positionToleranceMeters && sampleError == 0. && explorer.up == expected.up &&
        explorer.east == expected.east && explorer.south == expected.south &&
        explorer.surfaceGridOriginCells == expected.surfaceGridOriginCells) {
        return true;
    }
    std::fprintf(stderr,
                 "Target (%.17g %.17g %.17g) position error %.17g m (limit %.1g m), voxel centre difference %.17g m, "
                 "expected identical centres, axes and cell origins\n",
                 target.x, target.y, target.z, positionError, positionToleranceMeters, sampleError);
    return false;
}

inline bool arrivals(const SurfaceRelief& relief, SurfacePlayerCollision& collision) {
    // Measured approaches to 6194–6236 on seed 42. The first target differed by 60 mm in sample position.
    const auto lower = geographic(-87.60469131006415, 153.44256976852807);
    const auto upper = geographic(-87.60462694411525, 153.44333885761245);
    const auto restarted = terrain();
    for (const auto target : {geographic(-87.604659328287141, 153.44295191483025),
                              geographic(-87.60465880531406, 153.4429581636772), geographic(90., 180.),
                              geographic(-90., -180.), geographic(0., 180.), glm::normalize(glm::dvec3{1., 1., 1.})}) {
        auto fresh = placeSurfaceExplorer(target);
        fresh.pitchRadians = .34;
        const auto expectedLook = look(fresh);
        settleSurfaceLanding(fresh, radius, restarted);
        for (const auto start : {lower, upper, -target}) {
            auto traveler = placeSurfaceExplorer(start);
            traveler.pitchRadians = .34;
            settleSurfaceLanding(traveler, radius, relief);
            auto destination = relocateSurfaceExplorer(traveler, target, radius);
            settleSurfaceLanding(destination, radius, relief);
            const double error = glm::distance(look(destination), expectedLook);
            if (!sameColumn(destination, fresh, target) || !(error <= directionTolerance)) {
                std::fprintf(stderr, "Teleport look error %.17g, expected <= %.1g\n", error, directionTolerance);
                return false;
            }
        }

        // Rebase from beyond the free-chart range without paying a motion step or changing controls.
        auto distant = placeSurfaceExplorer(target - fresh.east * ((reanchorDistanceMeters + 1.) / radius));
        distant.chartMeters = (radius / glm::dot(target, distant.up)) *
                              glm::dvec2{glm::dot(target, distant.east), glm::dot(target, distant.south)};
        distant.altitudeMeters = 8.5;
        distant.radialVelocityMetersPerSecond = -2.;
        const auto previous = distant;
        advanceSurfaceExplorer(collision, distant, {}, radius, 9.81, 100000., 0., &relief);
        const double error = glm::distance(look(distant), look(previous));
        if (!sameColumn(distant, fresh, target) || !(error <= directionTolerance) ||
            distant.altitudeMeters != previous.altitudeMeters || distant.yawRadians != previous.yawRadians ||
            distant.radialVelocityMetersPerSecond != previous.radialVelocityMetersPerSecond) {
            std::fprintf(stderr,
                         "Rebase look error %.17g, expected <= %.1g and unchanged controls and vertical motion\n",
                         error, directionTolerance);
            return false;
        }
    }
    return true;
}

// Cross from the north pole's chart towards 90° east. Adjacent geographic bases turn by a quarter turn.
inline glm::dvec3 route(double meters) {
    return glm::normalize(glm::dvec3{700., radius, -meters});
}

inline SurfaceExplorer approach(double meters, const SurfaceRelief& relief) {
    auto traveler = placeSurfaceExplorer(route(meters));
    traveler.pitchRadians = 0.;
    traveler.yawRadians = std::atan2(-traveler.east.z, traveler.south.z);
    settleSurfaceLanding(traveler, radius, relief);
    return traveler;
}

inline bool crossWithQueuedInput(const SurfaceRelief& relief, SurfacePlayerCollision& collision, double boundary,
                                 bool flying) {
    auto traveler = approach(boundary - .02, relief);
    traveler.flying = flying;
    traveler.altitudeMeters = flying ? 4. : 0.;
    const auto start = traveler;
    constexpr double interval = 1. / 128.;
    SurfaceMotionTimeline timeline;
    for (const double time : {0., interval}) {
        if (!queueSurfaceMotion(timeline,
                                {{time}, {.forward = 1.}, start.yawRadians, start.pitchRadians, start.flying})) {
            return false;
        }
    }
    if (wakeSurfaceMotion(timeline, traveler, collision, {{2. * interval}, 5}, radius, 9.81, 100000., &relief) !=
        simulation::time::SimulationProgress::CaughtUp) {
        return false;
    }
    const double travel = (flying ? flightMetersPerSecond : walkMetersPerSecond) * 2. * interval;
    const auto expected = glm::normalize(surfaceExplorerDirection(start, radius) +
                                         look(start) * (travel / (radius + start.altitudeMeters)));
    const auto tangent = glm::normalize(look(start) - glm::dot(look(start), expected) * expected);
    const auto target = surfaceExplorerDirection(traveler, radius);
    auto restart = placeSurfaceExplorer(target);
    settleSurfaceLanding(restart, radius, relief);
    const double positionError = radius * glm::distance(target, expected);
    const double lookError = glm::distance(look(traveler), tangent);
    // Allow Jolt float velocities and first-order tangent integration over these two intervals.
    if (start.up != traveler.up && sameColumn(traveler, restart, target) && positionError < 1.e-6 &&
        lookError < 1.e-10 && traveler.altitudeMeters == start.altitudeMeters &&
        traveler.yawRadians == start.yawRadians) {
        return true;
    }
    std::fprintf(stderr,
                 "Polar crossing %.9g m, flight %d, position error %.17g m (limit 1e-6 m), "
                 "look error %.17g (limit 1e-10)\n",
                 travel, flying, positionError, lookError);
    return false;
}

inline world::Vector3Double vector(glm::dvec3 value) {
    return {value.x, value.y, value.z};
}

inline bool coveredCrossing(SurfacePlayerCollision& collision, double boundary) {
    // Tighten the mouth around an occupied floor, then walk along the strike through the chart cut.
    const auto center = glm::normalize(route(boundary) + glm::dvec3{1. / radius, 0., 0.});
    const auto normal = glm::normalize(glm::cross(glm::dvec3{0., 0., -1.}, center));
    const auto profile = [&](double mouth) {
        return terrain(
            {{.frame = {vector(radius * center), {vector(normal), vector(glm::cross(center, normal)), vector(center)}},
              .halfLengthMeters = 15.,
              .halfMouthMeters = mouth,
              .halfBaseMeters = 3.,
              .overlapMeters = 6.,
              .flankWidthMeters = 50.}});
    };
    const auto open = profile(2.), narrowed = profile(.25);
    auto traveler = approach(boundary - .02, open);
    const auto start = traveler;
    reconcileSurfaceSupport(traveler, radius, open, narrowed);
    advanceSurfaceExplorer(collision, traveler, {.forward = 1.}, radius, 9.81, 100000., 1. / 128., &narrowed);
    const auto floor = readSurfaceExplorerGroundElevationMeters(traveler, radius, &narrowed);
    if (traveler.up != start.up && traveler.insideSurfaceGap && floor == -6. && traveler.altitudeMeters == 0.) {
        return true;
    }
    std::fprintf(stderr, "Covered crossing floor %.17g m, altitude %.17g m, expected -6 and 0 m\n", floor,
                 traveler.altitudeMeters);
    return false;
}

inline bool blockedCrossing(SurfacePlayerCollision& collision, double boundary) {
    // The lip 31 cm beyond this cut misses the outgoing footprint but intersects the receiving one.
    // The same 2 cm horizontal flight must not lift the player across the four-metre step.
    const auto center = route(boundary + .31);
    const auto strike = glm::normalize(glm::cross(center, glm::dvec3{0., 0., -1.}));
    const auto rock = terrain(
        {{.frame = {vector(radius * center), {vector(glm::cross(strike, center)), vector(strike), vector(center)}},
          .halfLengthMeters = 15.,
          .halfStepMeters = 2.,
          .flankWidthMeters = 50.}});
    auto traveler = approach(boundary - .01, rock);
    traveler.flying = true;
    const auto feet = [&](const SurfaceExplorer& pose) {
        return readSurfaceExplorerGroundElevationMeters(pose, radius, &rock) + pose.altitudeMeters;
    };
    const auto start = traveler;
    const auto across = approach(boundary + .01, rock);
    const auto fly = [&] {
        advanceSurfaceExplorer(collision, traveler, {.forward = 1.}, radius, 9.81, 100000., .02 / flightMetersPerSecond,
                               &rock);
    };
    fly();
    const double stopped = feet(traveler);
    const bool blocked = traveler.chartMeters == start.chartMeters && traveler.up == start.up;
    traveler.altitudeMeters += 5.;
    fly();
    if (feet(start) == -2. && feet(across) == 2. && blocked && stopped == -2. && traveler.up == across.up &&
        feet(traveler) == 3.) {
        return true;
    }
    std::fprintf(stderr, "Seam contact at %.17g m, feet %.17g/%.17g/%.17g/%.17g m, expected -2/2/-2/3 m\n", boundary,
                 feet(start), feet(across), stopped, feet(traveler));
    return false;
}

} // namespace derivean::engine::test::surfaceChart

namespace derivean::engine::test {

inline bool verifySurfaceChart() {
    using namespace surfaceChart;
    const auto relief = terrain();
    SurfacePlayerCollision collision;
    const auto polar = approach(0., relief);
    double lower = 0., upper = reanchorDistanceMeters;
    while (upper - lower > 1.e-7) {
        const double middle = (lower + upper) * .5;
        (approach(middle, relief).up == polar.up ? lower : upper) = middle;
    }
    return arrivals(relief, collision) && crossWithQueuedInput(relief, collision, upper, false) &&
           crossWithQueuedInput(relief, collision, upper, true) && blockedCrossing(collision, upper) &&
           coveredCrossing(collision, upper);
}

} // namespace derivean::engine::test
