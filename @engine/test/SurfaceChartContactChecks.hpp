#pragma once

#include "planet/constant/PlanetConstants.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/constant/SurfacePlayerCollisionSettings.hpp"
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

inline world::TerrainRift transverseRift(double meters) {
    const auto center = route(meters);
    const auto strike = glm::normalize(glm::cross(center, glm::dvec3{0., 0., -1.}));
    return {.frame = {vector(radius * center), {vector(glm::cross(strike, center)), vector(strike), vector(center)}},
            .halfLengthMeters = 15.,
            .flankWidthMeters = 50.};
}

inline SurfaceRelief ledge(double boundary, double halfStepMeters) {
    // At this cut the two lattices put the same lip 34.25 cm and 28.25 cm beyond the cut.
    auto rift = transverseRift(boundary + .31);
    rift.halfStepMeters = halfStepMeters;
    return terrain({rift});
}

inline double feetMeters(const SurfaceExplorer& traveler, const SurfaceRelief& rock) {
    return readSurfaceExplorerGroundElevationMeters(traveler, radius, &rock) + traveler.altitudeMeters;
}

inline glm::dvec3 travelMeters(const SurfaceExplorer& start, const SurfaceExplorer& traveler) {
    return radius * (surfaceExplorerDirection(traveler, radius) - surfaceExplorerDirection(start, radius));
}

inline bool walkAcross(SurfacePlayerCollision& collision, double boundary, const SurfaceRelief& rock) {
    auto traveler = approach(boundary - .02, rock);
    const auto start = traveler;
    // The first step reaches the receiving footprint. Continue until the centre clears the riser.
    constexpr double interval = 1. / 128.;
    for (int tick = 1; tick <= 16; ++tick) {
        advanceSurfaceExplorer(collision, traveler, {.forward = .75}, radius, 9.81, 100000., interval, &rock);
        const double forward = -travelMeters(start, traveler).z;
        const double expected = tick * .75 * walkMetersPerSecond * interval;
        const double feet = feetMeters(traveler, rock);
        if (!(traveler.up != start.up && traveler.radialVelocityMetersPerSecond == 0. &&
              std::abs(feet - .125) <= surfacePlayerContactToleranceMeters &&
              std::abs(forward - expected) <= surfacePlayerContactToleranceMeters)) {
            std::fprintf(stderr,
                         "Walk across %.12g m, tick %d, forward %.12g m, feet %.12g m, expected %.12g and .125 m "
                         "within contact tolerance\n",
                         boundary, tick, forward, feet, expected);
            return false;
        }
    }
    return true;
}

inline bool airborneCrossing(SurfacePlayerCollision& collision, double boundary, const SurfaceRelief& rock) {
    constexpr double interval = 1. / 128.;
    for (bool flying : {true, false}) {
        auto traveler = approach(boundary - .02, rock);
        traveler.flying = flying;
        const auto start = traveler;
        advanceSurfaceExplorer(collision, traveler, {.forward = .75, .jump = !flying}, radius, 9.81, 100000., interval,
                               &rock);
        const double rise = flying ? 0. : interval * (jumpMetersPerSecond - .5 * 9.81 * interval);
        const double feet = feetMeters(traveler, rock);
        if (traveler.up != start.up || !(std::abs(feet - (rise - .125)) <= surfacePlayerContactToleranceMeters)) {
            std::fprintf(stderr, "Airborne stair, flying %d, feet %.12g m, expected %.12g m on original chart\n",
                         flying, feet, rise - .125);
            return false;
        }
    }
    return true;
}

inline bool slideAlong(SurfacePlayerCollision& collision, double boundary, const SurfaceRelief& rock, bool flying,
                       double lateral, double pitch = 0., double vertical = 0.) {
    auto traveler = approach(boundary - .01, rock);
    traveler.flying = flying;
    traveler.pitchRadians = pitch;
    const auto start = traveler;
    const double seconds = .02 / (flying ? flightMetersPerSecond : walkMetersPerSecond);
    advanceSurfaceExplorer(collision, traveler, {.forward = .707, .lateral = lateral, .vertical = vertical}, radius,
                           9.81, 100000., seconds, &rock);
    const auto displacement = travelMeters(start, traveler);
    const double feet = feetMeters(traveler, rock);
    // Only the lateral component of (cos(pitch), +/-1) survives. Allow float Jolt velocities
    // and the small tangent rotation over this 2 cm move, as in the unobstructed crossing.
    const double cosine = std::cos(start.pitchRadians);
    const double expectedFeet = -2. + .02 * (vertical + .707 * std::sin(start.pitchRadians) / (1. + cosine * cosine));
    if (!(traveler.up == start.up && std::abs(displacement.z) < 1.e-6 &&
          std::abs(displacement.x - .02 * lateral) < 1.e-6 && std::abs(feet - expectedFeet) < 1.e-6)) {
        std::fprintf(stderr,
                     "Slide at %.12g m, forward %.12g m, lateral %.12g m, feet %.12g m, expected 0, %.12g and "
                     "%.12g m within 1e-6 m\n",
                     boundary, -displacement.z, displacement.x, feet, .02 * lateral, expectedFeet);
        return false;
    }
    return true;
}

inline bool lowCeiling(SurfacePlayerCollision& collision, double boundary) {
    // At 1.3125 m from the rift axis the 3 - distance opening rounds down from
    // 1.75 to 1.625 m. Only the receiving footprint reaches that lower ceiling.
    auto rift = transverseRift(boundary - 1.);
    rift.halfBaseMeters = 3.;
    rift.overlapMeters = 2.75;
    rift.halfMouthMeters = 2.;
    const auto open = terrain({rift});
    rift.halfMouthMeters = .25;
    const auto roof = terrain({rift});
    auto traveler = approach(boundary - .02, open);
    reconcileSurfaceSupport(traveler, radius, open, roof);
    const auto start = traveler;
    advanceSurfaceExplorer(collision, traveler, {.forward = .75}, radius, 9.81, 100000., 1. / 128., &roof);
    if (traveler.up == start.up && traveler.insideSurfaceGap && feetMeters(traveler, roof) == -2.75) {
        return true;
    }
    std::fprintf(stderr, "Low ceiling at %.12g m, feet %.12g m, expected -2.75 m below roof on original chart\n",
                 boundary, feetMeters(traveler, roof));
    return false;
}

inline bool blockedCrossing(SurfacePlayerCollision& collision, double boundary, const SurfaceRelief& rock) {
    // The lip 31 cm beyond this cut misses the outgoing footprint but intersects the receiving one.
    // The same 2 cm horizontal flight must not lift the player across the four-metre step.
    auto traveler = approach(boundary - .01, rock);
    traveler.flying = true;
    const auto start = traveler;
    const auto across = approach(boundary + .01, rock);
    const auto fly = [&] {
        advanceSurfaceExplorer(collision, traveler, {.forward = 1.}, radius, 9.81, 100000., .02 / flightMetersPerSecond,
                               &rock);
    };
    fly();
    const double stopped = feetMeters(traveler, rock);
    const bool blocked = traveler.chartMeters == start.chartMeters && traveler.up == start.up;
    traveler.altitudeMeters += 5.;
    fly();
    if (feetMeters(start, rock) == -2. && feetMeters(across, rock) == 2. && blocked && stopped == -2. &&
        traveler.up == across.up && feetMeters(traveler, rock) == 3.) {
        return true;
    }
    std::fprintf(stderr, "Seam contact at %.17g m, feet %.17g/%.17g/%.17g/%.17g m, expected -2/2/-2/3 m\n", boundary,
                 feetMeters(start, rock), feetMeters(across, rock), stopped, feetMeters(traveler, rock));
    return false;
}

inline bool verifyChartContacts(SurfacePlayerCollision& collision, double boundary) {
    const auto stair = ledge(boundary, .125);
    const auto wall = ledge(boundary, 2.);
    return walkAcross(collision, boundary, stair) && airborneCrossing(collision, boundary, stair) &&
           slideAlong(collision, boundary, wall, true, .707) &&
           slideAlong(collision, boundary, wall, true, -.707, .4, .5) &&
           slideAlong(collision, boundary, wall, false, .707) && blockedCrossing(collision, boundary, wall) &&
           coveredCrossing(collision, boundary) && lowCeiling(collision, boundary);
}

} // namespace derivean::engine::test::surfaceChart
