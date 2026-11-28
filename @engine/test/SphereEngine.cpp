#include "game/type/Game.hpp"
#include "Expect.hpp"

#include <chrono>
#include <cmath>
#include <cstdio>
#include <thread>

using namespace derivean;

namespace {

Command idleCommand(double dt = 1.0 / 60.0) {
    Command cmd{};
    cmd.elapsed = dt;
    cmd.active = true;
    cmd.direction = {0, 0, -1};
    return cmd;
}

void testSphereBootAndStreaming() {
    const auto t0 = std::chrono::steady_clock::now();
    PlanetOptions opts{};
    opts.seed = 42;
    opts.age = 4.6e9;
    opts.cubeReach = 64;
    Game game(opts);
    const double bootMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();

    expect(bootMs < 5000.0, "Sphere-first Game must boot in < 5 s");
    expect(std::abs(sim::length(game.anchor.up) - 1.0) < 1e-12, "Tangent anchor up must be unit");
    expect(std::abs(sim::dot(game.anchor.east, game.anchor.up)) < 1e-12, "Tangent anchor east ⊥ up");
    expect(std::abs(sim::dot(game.anchor.south, game.anchor.up)) < 1e-12, "Tangent anchor south ⊥ up");

    Frame frame{};
    for (int step = 0; step < 60; ++step) {
        frame = advance(game, idleCommand());
        if (frame.streamingReady && !frame.cubes.added.empty()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    expect(frame.streamingReady, "Streaming must become ready quickly on sphere-first engine");
    expect(frame.ground.has_value(), "Frame must report simulated spherical ground height");
    expect(std::abs(std::hypot(frame.sun[0], frame.sun[1], frame.sun[2]) - 1.0) < 1e-6, "S2 Sun vector must be unit");
    expect(std::abs(std::hypot(frame.moon[0], frame.moon[1], frame.moon[2]) - 1.0) < 1e-6, "S2 Moon vector must be unit");
    expect(frame.sphere.radius == sim::PlanetRadius, "Frame must report Earth radius");
    expect(frame.sphere.digFloor >= 2500.0, "Frame must report physical brittle-ductile dig floor");
    expect(frame.weather.pressure > 30000.0 && frame.weather.pressure < 120000.0, "Spectral pressure must be Earth-like");

    const Inspection info = inspect(game, 0.0, 0.0);
    expect(info.size() >= 18, "Sphere inspect must report geology, thermal, and spectral weather fields");

    // Verify floating-origin ENU recentering when teleporting > 98.3 km across the sphere!
    const sim::Vec3 upBefore = game.anchor.up;
    const uint64_t epochBefore = game.anchorEpoch;
    Command jump = idleCommand();
    jump.teleport = Position{105000.0, frame.eye[1] + 200.0, 10000.0};
    const Frame recentered = advance(game, jump);
    expect(recentered.sphere.recentered, "Moving > 98304 m must recenter floating-origin ENU anchor");
    expect(game.anchorEpoch == epochBefore + 1, "Recentering must increment anchor epoch");
    expect(std::hypot(recentered.eye[0], recentered.eye[2]) < 1.0, "Eye must snap back near local (0, *, 0) after recenter");
    expect(sim::dot(upBefore, game.anchor.up) < 0.9999999, "Anchor radial normal must tilt along sphere curvature");

    // Verify global spherical teleport to the antipode and near the north pole re-anchors cleanly on the surface.
    const sim::Vec3 antipode{-game.anchor.up.x, -game.anchor.up.y, -game.anchor.up.z};
    Command globeJump = idleCommand();
    globeJump.teleportSphere = antipode;
    const Frame antipodeFrame = advance(game, globeJump);
    expect(antipodeFrame.sphere.recentered, "Global sphere teleport must mark recentered");
    expect(sim::dot(antipode, game.anchor.up) > 0.999999, "Global sphere teleport must re-anchor ENU to exact target direction");
    expect(std::hypot(antipodeFrame.eye[0], antipodeFrame.eye[2]) < 1.0, "Global sphere teleport must place player at local (0, *, 0)");
    expect(antipodeFrame.ground.has_value(), "Global sphere teleport must report surface ground height");

    // Verify epoch/age Instant alignment & seasonal pole illumination: Day ~175 must be Northern Summer Solstice
    // (North Pole +Z in 24h polar day, South Pole -Z in polar night) regardless of planet age (e.g., 4.6 or 5.0 Gyr)!
    expect(game.nature.sphere.instant.epoch == sim::J2000, "Instant epoch must stay anchored at J2000 (not planet age)");
    expect(game.nature.sphere.instant.age == opts.age, "Instant age must match planet age for deep-time physics");
    expect(frame.calendarEpoch == sim::J2000, "Frame calendarEpoch must report J2000");
    expect(frame.utcHour >= 0.0 && frame.utcHour < 24.0, "Frame utcHour must be valid mean solar UTC [0, 24)");
    expect(std::abs(frame.equationOfTime) < 1200.0, "Frame equationOfTime must be within ±20 min");
    expect(std::abs(frame.solarDay - sim::JulianDay) < 1.0, "Present-age solarDay must be ~86400 s");
    const sim::Vec3 summerSun = sim::normalized(game.nature.sphere.sky.sun);
    expect(summerSun.z > 0.35, "Mid-year (~Day 175) Sun must sit over Northern Hemisphere (+23° N, North Pole polar day)");

    // Verify time jump steps S2 Sun/Moon and spectral atmosphere without lag, and +182.6 days flips to Northern Winter.
    const Position sunBefore = recentered.sun;
    Command skip = idleCommand();
    skip.timeJump = 6.0 * 3600.0;
    const Frame later = advance(game, skip);
    const double sunMove = std::hypot(later.sun[0] - sunBefore[0], later.sun[1] - sunBefore[1], later.sun[2] - sunBefore[2]);
    expect(sunMove > 0.3, "6-hour time jump must move S2 Sun across the sky");

    Command halfYear = idleCommand();
    halfYear.timeJump = 182.62 * 86400.0;
    advance(game, halfYear);
    const sim::Vec3 winterSun = sim::normalized(game.nature.sphere.sky.sun);
    expect(winterSun.z < -0.35, "Half-year later (~Day 358) Sun must sit over Southern Hemisphere (-23° S, North Pole polar night)");

    // Verify a 5.0 Gyr deep-time sphere world ALSO keeps Instant.epoch = J2000 & North Pole in polar day at mid-year!
    const sim::SphereWorld future = sim::makeSphereWorld(1995, 5.0e9, 2, 16);
    expect(future.instant.epoch == sim::J2000, "5 Gyr world Instant.epoch must remain J2000");
    expect(future.instant.age == 5.0e9, "5 Gyr world Instant.age must preserve 5.0e9");
    expect(sim::normalized(future.sky.sun).z > 0.35, "5 Gyr world mid-year Sun must illuminate North Pole (not inverted)");

    std::printf("  [SphereEngine] boot %.1f ms | streamReady=%d | digFloor=%.0f m | T=%.1f C | recenter ok\n",
                bootMs, int(frame.streamingReady), frame.sphere.digFloor, frame.weather.temperature);
}

void testColumnDeterminism() {
    Nature nature(NatureOptions{42, 4.6e9, 2, 5, 42});
    const sim::TangentAnchor anchor = sim::anchorAt(sim::findSphereSpawn(nature.sphere));
    const ColumnRequest req{0, 0, 1, 1, anchor, true, 0, -1, true, {}};
    const ColumnResult a = generateColumn(nature.sphere.planet, req);
    const ColumnResult b = generateColumn(nature.sphere.planet, req);
    expect(a.low == b.low && a.high == b.high && a.chunks.size() == b.chunks.size(),
           "Sphere column generation must be 100% deterministic");
    expect(!a.chunks.empty(), "Surface column must produce solid terrain chunks");

    const CubeColumn cubes = buildCubes(nature.sphere.planet, anchor, {FinestCubes, 0, 0});
    expect(!cubes.chunks.empty() && cubes.faces > 0, "Sphere FarCubes must build meshes directly without flat tiles");

    // Verify 3D terrain relief is C0-continuous across Voronoi cell boundaries and noise octaves (no straight-line cliff cuts).
    const sim::IcoGrid& grid = *nature.sphere.planet.grid;
    int32_t cellA = 0, cellB = grid.neighbors[0][0];
    for (int32_t c = 0; c < grid.cells; ++c) {
        const sim::Basement ba = nature.sphere.planet.basement[size_t(c)];
        for (uint8_t k = 0; k < grid.degree[size_t(c)]; ++k) {
            const int32_t nb = grid.neighbors[size_t(c)][k];
            const sim::Basement bb = nature.sphere.planet.basement[size_t(nb)];
            if ((ba == sim::Basement::Orogen) != (bb == sim::Basement::Orogen)) {
                cellA = c;
                cellB = nb;
                break;
            }
        }
    }
    const sim::Vec3 mid = sim::normalized(grid.centre[size_t(cellA)] + grid.centre[size_t(cellB)]);
    const sim::Vec3 dir = sim::normalized(grid.centre[size_t(cellB)] - grid.centre[size_t(cellA)]);
    double prevH = sim::sampleSphereTerrain(nature.sphere.planet, sim::normalized(mid - dir * (200.0 / sim::PlanetRadius))).ground;
    double maxStep = 0.0;
    for (int i = -199; i <= 200; ++i) {
        const sim::Vec3 p = sim::normalized(mid + dir * (double(i) / sim::PlanetRadius));
        const double h = sim::sampleSphereTerrain(nature.sphere.planet, p).ground;
        maxStep = std::max(maxStep, std::abs(h - prevH));
        prevH = h;
    }
    expect(maxStep < 2.0, "Terrain ground height must stay C0-continuous across Voronoi/Orogen boundaries and 3D noise octaves");
}

} // namespace

void testSphereEngine() {
    testSphereBootAndStreaming();
    testColumnDeterminism();
}
