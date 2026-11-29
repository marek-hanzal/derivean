// Cohesive spherical engine boot, streaming, terrain, water and frame reanchoring scenarios (~340 lines).
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"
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

    const auto& planet = game.nature.sphere.planet;
    sim::Vec3 offshore{};
    for (const sim::Vec3 u : planet.grid->centre) {
        const auto candidate = sim::sampleSphereTerrain(planet, u);
        if (candidate.oceanConnected && candidate.ground < planet.seaLevel - 100.0) {
            offshore = u;
            break;
        }
    }
    expect(sim::length(offshore) > 0.0, "Water publication fixture requires an open-ocean column");
    Command toSea{};
    toSea.teleportSphere = offshore;
    advance(game, toSea);
    const double playbackTime = game.clock;
    Command tideJump{};
    tideJump.timeJump = 22357.0;
    const Frame tideFrame = advance(game, tideJump);
    const auto water = footingAt(game, tideFrame.eye);
    expect(game.clock == playbackTime && tideFrame.waves.time == playbackTime && tideFrame.waterFlow.has_value(),
           "Calendar jump must refresh water without advancing wave playback time");
    expect(tideFrame.overOcean && tideFrame.waterLevel && water.water
               && std::abs(*tideFrame.waterLevel - *water.water) < 1e-8,
           "Frame water level and engine footing must use the same tide and wave state");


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

    // Put the fixture away from the camera and test the actual Game::advance retry after arrival.
    const Cell chunk{1000, 1000, 1000};
    const Cell missing = chunk + Cell{1, 0, 0};
    const Cell seed = chunkBounds(chunk).min + Cell{ChunkSide - 1, 10, 10};
    const Cell brace = seed - Cell{1, 0, 0};
    game.world.streamed->loaded.insert(chunk);
    setVoxel(game.world, brace - Cell{1, 0, 0}, Material::Bedrock);
    setVoxel(game.world, brace, Material::Basalt);
    setVoxel(game.world, seed, Material::Basalt);
    auto cut = carve(game.world, brace, 1, BrushShape::Cube);
    expect(collapse(game.world, cut, &game.supportQueue).pieces.empty() && game.supportQueue.waiting.contains(seed),
           "A cut that reaches an unknown chunk awaits a support decision");
    markTerrainChanged(game, cut);
    loadChunk(game.world, ChunkVoxels{.key = missing});
    Command paused{};
    const Frame byArrival = advance(game, paused);
    expect(materialAt(game.world, seed) == Material::Air && byArrival.spawned.size() == 1 && !game.supportQueue.waiting.contains(seed),
           "Game publishes a newly unsupported body on chunk arrival without another edit");

    const Cell origin = chunkBounds(chunk).min + Cell{10, 10, 10};
    const Cell sandSupport = origin + Cell{0, 4, 0}, rock = origin + Cell{0, 5, 0};
    setVoxel(game.world, origin + Cell{0, 3, 0}, Material::Bedrock);
    setVoxel(game.world, sandSupport, Material::Till);
    setVoxel(game.world, rock, Material::Basalt);
    for (const Cell side : {Cell{-1, 4, 0}, Cell{0, 4, -1}, Cell{0, 4, 1}})
        setVoxel(game.world, origin + side, Material::Bedrock);
    for (const Cell floor : {Cell{1, 2, 0}, Cell{2, 1, 0}, Cell{3, 3, 0}, Cell{4, 3, 0}})
        setVoxel(game.world, origin + floor, Material::Bedrock);
    // The new deposit is retained by the mouth of the chute while it shortens the Till's slope ray.
    setVoxel(game.world, origin + Cell{3, 4, -1}, Material::Bedrock);
    setVoxel(game.world, origin + Cell{3, 4, 1}, Material::Bedrock);
    const Cell receiver = origin + Cell{3, 4, 0};
    game.sand.grains.push_back({cellCenter(receiver), {0.0, -1.0, 0.0}, Material::Sand});
    Frame byDeposition;
    advanceTerrainGrains(game, byDeposition, 1.0 / 120.0, 1e100);
    expect(materialAt(game.world, sandSupport) == Material::Air && materialAt(game.world, rock) == Material::Air
               && byDeposition.spawned.size() == 1,
           "A new deposit can wake a slope and transfer the newly unsupported rock into physics");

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

void testPolarTransportAndEditPersistence() {
    // DREV-034: minimal-arc geodesic parallel transport stays smooth across |up.z| > 0.999 and directly over the pole.
    sim::TangentAnchor cur = sim::anchorAt(sim::normalized(sim::Vec3{0.0, 0.06, 0.9982}));
    for (int step = 1; step <= 12; ++step) {
        const double y = 0.06 - double(step) * 0.01;
        const sim::Vec3 nextDir = sim::normalized(sim::Vec3{0.0, y, std::sqrt(std::max(0.0, 1.0 - y * y))});
        const sim::TangentAnchor next = sim::transportAnchor(cur, nextDir);
        const double eastCont = sim::dot(cur.east, next.east);
        const double det = sim::dot(sim::cross(next.east, next.up), next.south);
        expect(eastCont > 0.99, "Parallel transport must keep East continuous across North Pole (no 90 deg jump)");
        expect(std::abs(det - 1.0) < 1e-12, "Parallel-transported TangentAnchor must stay right-handed orthonormal");
        cur = next;
    }

    // DREV-012: voxel edits, EditStore journal, and water budget survive teleportSphere away+back & recenter > 98.3 km.
    PlanetOptions opts{};
    opts.seed = 42;
    opts.age = 4.6e9;
    opts.cubeReach = 64;
    Game game(opts);
    const sim::Vec3 originUp = game.anchor.up;
    const auto streamUntilReady = [&](bool active = true) {
        Frame f{};
        Command idle = idleCommand();
        idle.active = active;
        for (int s = 0; s < 120; ++s) {
            f = advance(game, idle);
            if (f.streamingReady && game.world.chunks.size() > 0 && f.pendingChunks == 0) break;
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
        return f;
    };
    Frame ready = streamUntilReady();
    expect(ready.streamingReady && ready.ground.has_value(), "Initial stream ready before editing");

    // Pick a solid voxel directly under the player's feet and an air voxel just beside/above it to test dig + place.
    const Position feet = game.physics.feet();
    const Cell solidCell = cellAt({feet[0] + 1.5, *ready.ground - 0.5, feet[2]});
    const Cell airCell = cellAt({feet[0] + 1.5, *ready.ground + 1.25, feet[2]});
    expect(materialAt(game.world, solidCell) != Material::Air, "Probe cell below ground must be solid");
    expect(materialAt(game.world, airCell) == Material::Air, "Probe cell above ground must be Air");

    setVoxel(game.world, solidCell, Material::Air);
    setVoxel(game.world, airCell, Material::Basalt);
    markTerrainChanged(game, std::array{solidCell, airCell});
    // Also seed a small water pocket and a 2x2x2 debris boulder and verify exact round-trip survival.
    const Cell waterCell = cellAt({feet[0] - 1.5, *ready.ground + 1.0, feet[2]});
    seedWater(game.water, game.world, {waterCell, waterCell + Cell{1, 1, 1}}, WaterUnits);
    constexpr int poreUnits = 8;
    const Cell moistCell = airCell;
    game.water.poreWater[moistCell] = poreUnits; // eight water quanta fit the placed basalt
    game.water.budget.infiltrated = poreUnits;
    game.water.budget.initial += poreUnits;
    const uint64_t waterInitialBefore = game.water.budget.initial;
    expect(waterInitialBefore == uint64_t(WaterUnits + poreUnits), "Seeded water initial budget recorded");

    const Cell debrisMin = cellAt({feet[0] + 3.0, *ready.ground + 4.0, feet[2]});
    VoxelPiece testPiece{Voxels({debrisMin, debrisMin + Cell{2, 2, 2}}), 20.0f, 0.7f};
    for (int y = debrisMin.y; y < debrisMin.y + 2; ++y)
        for (int z = debrisMin.z; z < debrisMin.z + 2; ++z)
            for (int x = debrisMin.x; x < debrisMin.x + 2; ++x)
                testPiece.voxels[{x, y, z}] = Material::Basalt;
    Frame spawnFrame{};
    spawnDebrisPiece(game, spawnFrame, testPiece);
    expect(game.bodies.size() == 1, "Test debris boulder spawned");
    const Position debrisPosBefore = game.physics.pose(game.bodies[0].id).position;

    // 1. Teleport to the antipode and confirm journal, stashed water accounting & zero fake debris loss.
    Command toAntipode = idleCommand();
    toAntipode.teleportSphere = sim::Vec3{-originUp.x, -originUp.y, -originUp.z};
    advance(game, toAntipode);
    expect(!game.edits.log.empty(), "Edit journal must survive antipodal teleportSphere");
    expect(game.water.budget.initial == waterInitialBefore, "Water budget initial must survive antipodal teleportSphere");
    uint64_t awayBricks = 0;
    forEachWater(game.water, [&](Cell, int amt) { awayBricks += uint64_t(amt); });
    expect(awayBricks == game.water.budget.bulk && game.water.budget.bulk == 0 && game.water.budget.stashed == uint64_t(WaterUnits),
           "While away at antipode, active bulk == bricks == 0 and stashed accounts for distant water");
    expect(game.water.poreWater.empty() && game.stashedPoreWater.size() == 1 && game.water.budget.infiltrated == poreUnits,
           "Pore water stashes without changing the subsurface budget");
    expect(game.bodies.empty() && game.stashedDebris.size() == 1 && game.debrisEscapedKg == 0.0,
           "Teleport stashing must preserve debris in ECEF without inflating debrisEscapedKg");

    // 2. Teleport back to originUp, stream chunks back in, and verify dug Air, placed Basalt, water & debris position!
    Command backHome = idleCommand();
    backHome.active = false;
    backHome.teleportSphere = originUp;
    advance(game, backHome);
    expect(game.bodies.size() == 1, "Stashed debris must restore upon returning to original anchor");
    const Position debrisPosAfter = game.physics.pose(game.bodies[0].id).position;
    const double debrisShift = std::hypot(
        debrisPosAfter[0] - debrisPosBefore[0],
        debrisPosAfter[1] - debrisPosBefore[1],
        debrisPosAfter[2] - debrisPosBefore[2]);
    expect(debrisShift < 0.01, "Restored debris must return to exact bounds.min origin (zero -half shift)");
    uint64_t homeBricks = 0;
    forEachWater(game.water, [&](Cell, int amt) { homeBricks += uint64_t(amt); });
    expect(homeBricks == game.water.budget.bulk && game.water.budget.bulk == uint64_t(WaterUnits) && game.water.budget.stashed == 0,
           "Returning home restores exact water bulk == bricks and drains stashed to 0");
    // This fixture tests restoration. Its floating water is deliberately free to fall once play resumes.
    streamUntilReady(false);
    expect(materialAt(game.world, solidCell) == Material::Air, "Dug voxel must remain Air after teleport away and back");
    expect(materialAt(game.world, airCell) == Material::Basalt, "Placed voxel must remain Basalt after teleport away and back");
    expect(waterAt(game.water, waterCell) == WaterUnits, "Stashed water voxel must restore after teleport away and back");
    expect(game.water.poreWater.contains(moistCell) && game.water.poreWater.at(moistCell) == poreUnits
               && game.stashedPoreWater.empty() && game.water.budget.infiltrated == poreUnits,
           "Returning restores pore water and its occupied capacity at the same voxel");

    // 3. Recenter > 98,304 m away and verify edits.log is still readable via takeEdits().
    Command farShift = idleCommand();
    farShift.teleport = Position{105000.0, *ready.ground + 100.0, 0.0};
    const Frame rec = advance(game, farShift);
    expect(rec.sphere.recentered, "Moving > 98304 m must recenter");
    const auto logged = takeEdits(game);
    expect(!logged.empty(), "takeEdits() must still return player edits after recenter");
    std::printf("  [SphereEngine] DREV-034 polar transport & DREV-012 persistent edits/water verified (%zu edits)\n",
                logged.size());
}

} // namespace

void testSphereEngine() {
    testSphereBootAndStreaming();
    testColumnDeterminism();
    testPolarTransportAndEditPersistence();
}
