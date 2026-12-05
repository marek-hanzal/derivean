// Cohesive voxel-world, contact, sediment and water regression scenes (about 260 lines).
#include "game/type/Frame.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "granular/type/Sand.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "particles/type/VoxelContact.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/type/World.hpp"
#include "terrain/fn/Terrain.hpp"
#include "terrain/type/Column.hpp"
#include "voxel/type/Mesh.hpp"
#include "water/fn/CoastalWaves.hpp"
#include "water/type/Water.hpp"
#include "water/type/WaterTransfer.hpp"

#include <chrono>
#include <iostream>
#include <thread>

#include "WaterChecks.hpp"

using namespace derivean;

namespace {

void sparseTerrain() {
    VoxelWorld world;
    const Cell floor{-1, -1025, -1};
    const Cell sky{-1, 1025, -1};
    expect(chunkOf(floor).y == -33 && chunkOf(sky).y == 32, "Chunks must be addressed along Y");
    expect(materialAt(world, floor) == Material::Air, "Unexpected material in empty world");
    setVoxel(world, floor, Material::Bedrock);
    setVoxel(world, sky, Material::Shale);
    expect(sampleWorld(world, chunkBounds(chunkOf(floor)))[floor] == Material::Bedrock, "Deep tile did not round trip");
    expect(sampleWorld(world, chunkBounds(chunkOf(sky)))[sky] == Material::Shale, "Sky tile did not round trip");
    expect(carve(world, floor, 1, BrushShape::Cube).size() == 1, "Lowest authored material should be destructible");
    expect(!inVoid(world, -1000) && inVoid(world, WorldFloor - 1), "Only the world floor bounds the world, whatever material is left");
    removeVoxel(world, sky);
    expect(world.chunks.empty(), "Empty tiles survived removal");
}

void independentTroughsAndVoid() {
    VoxelWorld world;
    world.voidLevel = -6;
    WaterState water;
    constexpr int upper = 65, lower = -66;
    trough(world, upper, 4);
    trough(world, lower, 5);
    seedWater(water, world, {{-2, upper + 1, -2}, {3, upper + 3, 3}});
    seedWater(water, world, {{-2, lower + 1, -2}, {3, lower + 2, 3}});
    const auto firstBelow = below(water, 0);
    simulate(water, world, 120);
    expect(below(water, 0) == firstBelow && water.parcels.empty() && water.budget.escaped == 0,
           "Vertically aligned volumes should remain separate");
    expect(!meshWater(water, world, chunkOf({0, upper + 1, 0})).empty() &&
           !meshWater(water, world, chunkOf({0, lower + 1, 0})).empty(),
           "Both water sheets should be projected independently");

    const auto upperBreach = carve(world, {0, upper, 0}, 3, BrushShape::Cube);
    wakeWater(water, upperBreach);
    simulate(water, world, 110);
    expect(water.budget.airborne > 0 && water.budget.escaped == 0, "Water should still be flying toward the lower catch");
    simulate(water, world, 510);
    expect(below(water, 0) > firstBelow && water.budget.escaped == 0, "Water did not reach the lower channel");

    const auto lowerBreach = carve(world, {0, lower, 0}, 3, BrushShape::Cube);
    wakeWater(water, lowerBreach);
    simulate(water, world, 450);
    expect(water.budget.escaped > 0, "Opening the lower floor should permit permanent escape");
}

void damAndDisplacement() {
    VoxelWorld world;
    WaterState water;
    constexpr int floor = 136;
    trough(world, floor, 5);
    fillBox(world, {{0, floor + 1, -3}, {1, floor + 8, 4}}, Material::Clay);
    seedWater(water, world, {{-4, floor + 1, -3}, {0, floor + 4, 4}});
    const auto downstream = [&] {
        uint64_t count = 0;
        forEachWater(water, [&](Cell point, int amount) { if (point.x > 0) count += uint64_t(amount); });
        return count;
    };
    simulate(water, world, 180);
    expect(downstream() == 0 && water.budget.escaped == 0, "Full-height dam leaked");
    const auto cut = carve(world, {0, floor + 1, 0}, 1, BrushShape::Cube);
    wakeWater(water, cut);
    simulate(water, world, 250);
    expect(downstream() > 0, "A low breach should release stored water");
    const Cell plug{0, floor + 1, 0};
    expect(displaceWater(water, world, plug), "Placing in water should displace the volume");
    setVoxel(world, plug, Material::Clay);
    wakeWater(water, plug);
    checkBalance(water);
    const auto downstreamBefore = downstream();
    simulate(water, world, 160);
    expect(waterAt(water, plug) == 0 &&
           downstream() <= downstreamBefore + WaterUnits * 4, "Rebuilt plug allowed more water to cross");
}

void roofedPipe() {
    VoxelWorld world;
    WaterState water;
    fillBox(world, {{-2, -100, -2}, {9, -91, 3}}, Material::Basalt);
    fillBox(world, {{-1, -99, 0}, {8, -98, 1}}, Material::Air);
    fillBox(world, {{-1, -98, 0}, {0, -91, 1}}, Material::Air);
    fillBox(world, {{7, -98, 0}, {8, -91, 1}}, Material::Air);
    seedWater(water, world, {{-1, -99, 0}, {8, -98, 1}});
    seedWater(water, world, {{-1, -98, 0}, {0, -94, 1}});
    simulate(water, world, 420);
    expect(waterAt(water, {7, -97, 0}) > 0, "Pressure should pass through a roofed, full conduit");
    expect(!water.budget.escaped, "Sealed pipe lost water");
}

void remoteCatch() {
    VoxelWorld world;
    WaterState water;
    trough(world, -512, 4);
    seedWater(water, world, {{0, 40, 0}, {1, 41, 1}});
    simulate(water, world, 900);
    expect(below(water, -500) && !water.budget.escaped, "Water failed to find terrain far outside the local chunks");
}

void saturatedImpactSpreadsSideways() {
    VoxelWorld world;
    WaterState water;
    fillBox(world, {{-2, -1, -2}, {3, 0, 3}}, Material::Basalt);
    seedWater(water, world, {{0, 0, 0}, {1, 2, 1}});
    constexpr int amount = WaterUnits / 4;
    water.parcels.push_back({cellCenter({0, 1, 0}), {0, -1, 0}, amount});
    water.budget.airborne += amount;
    water.budget.initial += amount;

    simulate(water, world, 1);
    expect(water.parcels.empty(), "Airborne water stalled at a full impact column");
    expect(below(water, 1) == WaterUnits + amount, "The excess did not flow sideways at the impact");
}

void weakBearingFails() {
    VoxelWorld world;
    fillBox(world, {{-40, 0, -2}, {41, 1, 3}}, Material::Basalt);
    setVoxel(world, {0, 0, 0}, Material::Bedrock);
    fillBox(world, {{-1, 6, -1}, {2, 8, 2}}, Material::Basalt);
    fillBox(world, {{0, 1, 0}, {1, 6, 1}}, Material::Leaf);
    fillBox(world, {{1, 1, 0}, {2, 6, 1}}, Material::Timber);

    auto cut = carve(world, {1, 5, 0}, 1, BrushShape::Cube);
    const auto detached = collapse(world, cut);
    expect(detached.pieces.size() == 1 && detached.pieces.front().mass > 100,
           "A leaf cannot support the slab after its timber brace is cut");
    expect(materialAt(world, {0, 6, 0}) == Material::Air, "Detached rock remained in the terrain");

    // Opposite cuts in a slab with an explicit foundation must leave it attached.
    VoxelWorld slab;
    fillBox(slab, {{-40, 0, -2}, {41, 1, 3}}, Material::Basalt);
    setVoxel(slab, {0, 0, 0}, Material::Bedrock);
    std::vector<Cell> multiCut;
    removeVoxel(slab, {-35, 0, 0});
    multiCut.push_back({-35, 0, 0});
    removeVoxel(slab, {35, 0, 0});
    multiCut.push_back({35, 0, 0});
    const auto slabDrop = collapse(slab, multiCut);
    expect(slabDrop.pieces.empty() && materialAt(slab, {38, 0, 0}) == Material::Basalt
               && materialAt(slab, {-38, 0, 0}) == Material::Basalt,
           "Multi-seed cut must not fracture an anchored closed-world slab");

    // DREV-037: detached 32768-voxel granite slab (32x32x32 = 64 m³) in a streamed world must collapse rather than hang.
    VoxelWorld streamed;
    streamed.streamed.emplace();
    for (int cz = -1; cz <= 2; ++cz)
        for (int cy = -1; cy <= 2; ++cy)
            for (int cx = -1; cx <= 2; ++cx) streamed.streamed->loaded.insert({cx, cy, cz});
    fillBox(streamed, {{0, 10, 0}, {32, 42, 32}}, Material::Granite);
    setVoxel(streamed, {16, 9, 16}, Material::Granite);
    removeVoxel(streamed, {16, 9, 16});
    std::vector<Cell> bigCut{{16, 9, 16}};
    const auto bigDrop = collapse(streamed, bigCut);
    expect(bigDrop.pieces.size() == 1 && materialAt(streamed, {16, 26, 16}) == Material::Air,
           "Detached 32768-voxel (64 m³) granite slab in streamed world must collapse into debris");

    // DREV-037: streamed collapse must crush Material::Leaf beneath falling granite (not fuse leaves into rock debris).
    fillBox(streamed, {{2, 12, 2}, {4, 14, 4}}, Material::Granite);
    fillBox(streamed, {{2, 10, 2}, {4, 12, 4}}, Material::Leaf);
    setVoxel(streamed, {2, 9, 2}, Material::Granite);
    removeVoxel(streamed, {2, 9, 2});
    std::vector<Cell> leafCut{{2, 9, 2}};
    const auto leafDrop = collapse(streamed, leafCut);
    bool anyLeafInDebris = false;
    for (const auto& piece : leafDrop.pieces) {
        for (Material m : piece.voxels.cells) if (m == Material::Leaf) anyLeafInDebris = true;
    }
    expect(leafDrop.pieces.size() == 1 && !anyLeafInDebris && leafDrop.loose.size() == 8
               && materialAt(streamed, {2, 10, 2}) == Material::Air,
           "Streamed collapse must crush leaves beneath falling granite rather than fusing them into debris");
}

void contactsAndSediment() {
    VoxelWorld world;
    world.voidLevel = -2;
    WaterState water;
    JoltRuntime physics;
    physics.returnPlayer({0.5, 0.025, 1.7});
    const auto hit = physics.sweepMoving({0.5, 2.2, 1.7}, {0.5, 0.7, 1.7}, 0.5 * VoxelSize);
    expect(hit && hit->normal[1] > 0.6, "The physical player capsule should be hit from above");
    fillBox(world, {{-3, -4, -3}, {3, -3, 3}}, Material::Shale);
    SandState sand;
    const Cell positions[]{{0, 14, 0}, {10, 14, 10}};
    scatterSand(sand, positions);
    std::vector<Cell> landed;
    for (int i = 0; i < 300; ++i) stepSand(sand, world, water, 1.0 / 120.0, landed);
    expect(sand.deposited == 1 && sand.escaped == 1 && sand.grains.empty(),
           "Sand should settle on contact and be lost across the void");
    expect(landed.size() == 1 && materialAt(world, landed.front()) == Material::Sand,
           "Settled sand must become world material");
}

void coastalSwash() {
    // DREV-018 part A: sealed granite pits behind a tall dike receive 0 units from calm coastal swash.
    VoxelWorld sealed;
    for (int z = -10; z <= 10; ++z)
        for (int x = -10; x <= 10; ++x) {
            setVoxel(sealed, {x, -1, z}, Material::Granite);
            if ((x + 10) % 2 == 0 || (z + 10) % 2 == 0)
                for (int y = 0; y < 6; ++y) setVoxel(sealed, {x, y, z}, Material::Granite);
        }
    WaterState swashWater;
    water::WaveField calm{};
    calm.seaLevel = 0.14;
    uint64_t cursor = 0;
    for (int tick = 0; tick < 300; ++tick) stepCoastalWaves(swashWater, sealed, calm, {0, 1.4, 0}, cursor);
    expect(swashWater.budget.bulk == 0 && swashWater.budget.oceanInflow == 0,
           "Sealed granite pits must receive zero swash water");

    // DREV-018 part A2: sealed 8 m wide dry dike (64x64 voxels, 3 m tall walls) with still sea 0.14 m and lower
    // interior floor must receive 0 swash units (no false ocean connectivity from arbitrary search perimeter!).
    {
        VoxelWorld dike;
        for (int z = -32; z <= 32; ++z)
            for (int x = -32; x <= 32; ++x) {
                const bool wall = (std::abs(x) == 32 || std::abs(z) == 32);
                if (wall) {
                    for (int y = -4; y <= 24; ++y) setVoxel(dike, {x, y, z}, Material::Granite);
                } else if (x < -12) {
                    setVoxel(dike, {x, -4, z}, Material::Granite);
                } else {
                    setVoxel(dike, {x, -1, z}, Material::Granite);
                }
            }
        WaterState dikeWater;
        water::WaveField stillSea{};
        stillSea.seaLevel = 0.14;
        uint64_t dikeCursor = 0;
        for (int tick = 0; tick < 300; ++tick) stepCoastalWaves(dikeWater, dike, stillSea, {0, 1.4, 0}, dikeCursor);
        expect(dikeWater.budget.bulk == 0 && dikeWater.budget.oceanInflow == 0,
               "Sealed 8 m wide dry dike must receive zero swash water");
    }

    // DREV-018 part A3: streamed sealed dry dike with interior depression (ck.y >= sky[col]) gets 0 swash.
    {
        VoxelWorld sDike;
        sDike.streamed.emplace();
        for (int cz = -2; cz <= 1; ++cz)
            for (int cx = -2; cx <= 1; ++cx) {
                sDike.streamed->sky[{cx, 0, cz}] = 0;
                for (int cy = -1; cy <= 1; ++cy) sDike.streamed->loaded.insert({cx, cy, cz});
            }
        for (int z = -20; z <= 20; ++z)
            for (int x = -20; x <= 20; ++x) {
                const bool wall = (std::abs(x) == 20 || std::abs(z) == 20);
                if (wall) {
                    for (int y = -4; y <= 16; ++y) setVoxel(sDike, {x, y, z}, Material::Granite);
                } else {
                    setVoxel(sDike, {x, -1, z}, Material::Granite);
                }
            }
        sDike.streamed->loaded.erase({0, 0, 0});
        WaterState sDikeWater;
        water::WaveField sea{};
        sea.seaLevel = 0.14;
        uint64_t cur = 0;
        for (int tick = 0; tick < 300; ++tick) stepCoastalWaves(sDikeWater, sDike, sea, {0, 1.4, 0}, cur);
        expect(sDikeWater.budget.bulk == 0 && sDikeWater.budget.oceanInflow == 0,
               "Streamed sealed dry dike with interior ck.y >= sky[col] must receive zero swash");
    }

    // A deep depression inside a wider enclosure is not proof of an ocean connection.
    VoxelWorld basin;
    for (int z = -32; z <= 32; ++z)
        for (int x = -32; x <= 32; ++x) {
            setVoxel(basin, {x, -4, z}, Material::Granite);
            if (std::abs(x) == 32 || std::abs(z) == 32)
                for (int y = -3; y <= 23; ++y) setVoxel(basin, {x, y, z}, Material::Granite);
        }
    setVoxel(basin, {0, -1, 0}, Material::Granite);
    for (int y = -3; y <= 23; ++y) {
        setVoxel(basin, {-1, y, 0}, Material::Granite);
        setVoxel(basin, {0, y, -1}, Material::Granite);
    }
    WaterState basinWater;
    uint64_t basinCursor = 0;
    for (int tick = 0; tick < 3000; ++tick) stepCoastalWaves(basinWater, basin, calm, {0, 1.4, 0}, basinCursor);
    expect(basinWater.budget.oceanInflow == 0, "A deeper interior depression cannot source ocean swash");
    for (int y = -3; y <= 23; ++y) removeVoxel(basin, {32, y, 0});
    basinCursor = 0;
    for (int tick = 0; tick < 3000; ++tick) stepCoastalWaves(basinWater, basin, calm, {0, 1.4, 0}, basinCursor);
    expect(waterAt(basinWater, {0, 0, 0}) > 0 && basinWater.budget.oceanInflow == basinWater.budget.bulk,
           "Opening a path to the ocean admits swash with exact budget accounting");

    VoxelWorld ledge;
    for (int z = -8; z <= 8; ++z)
        for (int x = -8; x <= 8; ++x) setVoxel(ledge, {x, -13, z}, Material::Granite);
    setVoxel(ledge, {0, 0, 0}, Material::Granite);
    for (int y = -12; y <= 16; ++y) {
        setVoxel(ledge, {-1, y, 0}, Material::Granite);
        setVoxel(ledge, {0, y, -1}, Material::Granite);
    }
    water::WaveField surge{};
    water::WaveImpulse crest{};
    crest.origin = {0.0625, 0.0, 0.0625};
    crest.amplitude = 0.5;
    surge.impulses.push_back(crest);
    WaterState overtopped;
    uint64_t waveCursor = 0;
    for (int tick = 0; tick < 4000; ++tick)
        stepCoastalWaves(overtopped, ledge, surge, {0.0625, 1.4, 0.0625}, waveCursor);
    expect(waterAt(overtopped, {0, 1, 0}) > 0 && overtopped.budget.oceanInflow == overtopped.budget.bulk,
           "A verified wet crest can overtop a dry receiver above the mean waterline");
}

void activeGlobalEventFrameProjection() {
    planet::World w{};
    w.instant.seconds = 600.0;
    seismology::GeoEvent eq{};
    eq.id = 77;
    eq.kind = seismology::GeoEventKind::Earthquake;
    eq.unitDir = {0.0, 1.0, 0.0};
    eq.startSeconds = 0.0;
    eq.durationSec = 3600.0;
    eq.magnitude = 8.6;
    eq.submarine = true;
    eq.tsunamiSource = true;
    w.activeEvents.push_back(eq);

    // Without a connected wet ocean grid, tsunami radar must never fabricate a synthetic tsunami ETA.
    const auto dryEvents = planet::queryActiveGlobalEvents(w, {1.0, 0.0, 0.0});
    expect(dryEvents.size() == 1 && dryEvents[0].kind == planet::ActiveGlobalEventKind::MajorEarthquake
               && !dryEvents[0].hasEta && !dryEvents[0].arrived && dryEvents[0].etaSeconds == 0.0,
           "Dry/gridless world keeps far-field M8+ quake marker without synthetic tsunami or out-of-domain seismic ETA");

    // Populate a connected wet ocean grid so shared wet-graph tsunami routing resolves a physical ETA.
    w.planet.grid = grid::makePlanetaryGrids(grid::PlanetaryGridSpec::fromLevels(2, 2, 4)).tectonic;
    const size_t n = size_t(w.planet.grid->cells);
    w.planet.ocean.surfaceWater = 1.0;
    w.planet.ocean.seaLevel = 0.0;
    w.planet.ocean.oceanWet.assign(n, 1);
    w.planet.topography.elevation.assign(n, -4000.0f);

    Frame frame{};
    frame.activeGlobalEvents = planet::queryActiveGlobalEvents(w, {1.0, 0.0, 0.0});
    expect(frame.activeGlobalEvents.size() == 2
               && frame.activeGlobalEvents[0].kind == planet::ActiveGlobalEventKind::Tsunami
               && frame.activeGlobalEvents[0].hasEta && !frame.activeGlobalEvents[0].arrived
               && frame.activeGlobalEvents[1].kind == planet::ActiveGlobalEventKind::MajorEarthquake
               && !frame.activeGlobalEvents[1].hasEta && !frame.activeGlobalEvents[1].arrived,
           "Frame::activeGlobalEvents ranks propagating tsunami ETA ahead of far-field M8+ quake marker");
}

void frozenOceanSpawnAndSeaIceCollision() {
    planet::World sw{};
    sw.planet = planet::evolvePlanet(77, 0.0, grid::PlanetaryGridSpec::fromLevels(2, 2, 4));
    const auto& g = *sw.planet.grid;
    const size_t n = size_t(g.cells);
    sw.planet.crust.magmaShare.assign(n, 0.0f);
    sw.planet.crust.basement.assign(n, petrology::Basement::Oceanic);
    sw.planet.topography.elevation.assign(n, -3000.0f);
    sw.planet.crust.felsic.assign(n, 0.0);
    sw.planet.crust.basalt.resize(n);
    sw.planet.crust.sediment.assign(n, 0.0);
    sw.planet.crust.basaltSediment.assign(n, 0.0);
    sw.planet.climate.temperature.assign(n, 240.0f);
    sw.planet.climate.precipitation.assign(n, 0.2f);
    sw.planet.ocean.seaLevel = 0.0;
    sw.planet.ocean.salinity = 35.0;
    sw.planet.ocean.oceanSalinity.assign(n, 35.0f);
    sw.planet.ocean.oceanWet.assign(n, 1);
    sw.planet.ocean.oceanMask.assign(n, 1.0f);
    sw.planet.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    sw.planet.ocean.marineCellM3.resize(n);
    double totalMarine = 0.0;
    for (size_t i = 0; i < n; ++i) {
        sw.planet.crust.basalt[i] = 7'000.0 * g.area[i];
        sw.planet.ocean.marineCellM3[i] = 3000.0 * g.area[i];
        totalMarine += sw.planet.ocean.marineCellM3[i];
    }
    sw.planet.ocean.surfaceWater = totalMarine;
    sw.planet.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    sw.planet.ice.thicknessM.assign(n, 0.0f);
    sw.planet.ocean.seaIce.assign(n, 1.0f);

    const geometry::Vec3 targetDir = g.centre[0];
    const terrain::TerrainColumn col = planet::samplePlanetTerrain(sw, targetDir);
    expect(col.iceThicknessM == 0.0 && col.seaIceThicknessM >= 2.0 && col.seaIceTopM > col.seaLevel,
           "Frozen deep ocean must materialize floating sea-ice slab with positive freeboard");

    const SphereStart start = findSphereStart(sw, std::nullopt, WorldFloor, nullptr, targetDir);
    expect(start.feet[1] > col.seaLevel && start.feet[1] >= col.seaIceTopM,
           "findSphereStart on frozen deep ocean must spawn player above seaLevel on sea-ice freeboard");

    // Generate the voxel column at the spawn point and verify compact floating Ice slab + Jolt support.
    VoxelWorld vw;
    vw.streamed.emplace();
    JoltRuntime physics;
    for (int cz = -1; cz <= 0; ++cz) {
        for (int cx = -1; cx <= 0; ++cx) {
            ColumnRequest req{cx, cz, 1, 1, start.anchor, true, -2, 1, WorldFloorLevel, false, {}, {}};
            ColumnResult res = generateColumn(sw.planet, req);
            expect(res.chunks.size() <= 8,
                   "Floating sea-ice column over 3 km abyssal ocean must generate a compact slab band, not km of water");
            for (ColumnChunk& ch : res.chunks) {
                const Cell key = ch.voxels.key;
                const bool occupied = ch.voxels.occupied != 0;
                loadChunk(vw, std::move(ch.voxels));
                if (occupied) physics.addTerrain(sampleWorld(vw, chunkBounds(key)));
            }
        }
    }

    const Cell freeboardCell = cellAt({0.0, col.seaLevel + 0.5 * double(VoxelSize), 0.0});
    const Cell deepWaterCell = cellAt({0.0, col.seaIceBottomM - 1.0, 0.0});
    expect(materialAt(vw, freeboardCell) == Material::Ice,
           "Frozen ocean voxel column must contain solid Material::Ice above seaLevel");
    expect(materialAt(vw, deepWaterCell) == Material::Air,
           "Water column below floating sea-ice draft must remain open (non-solid)");

    physics.returnPlayer(start.feet);
    PlayerMove idle{};
    for (int step = 0; step < 90; ++step) physics.movePlayer(1.0f / 120.0f, idle);
    const Position settledFeet = physics.feet();
    const Cell supportCell = cellAt({settledFeet[0], settledFeet[1] - 0.05, settledFeet[2]});
    expect(physics.onGround() && settledFeet[1] > col.seaLevel && materialAt(vw, supportCell) == Material::Ice,
           "Player spawned on frozen deep ocean must settle dry above seaLevel supported by solid Material::Ice");

    // Contrast: warm open ocean (seaIce == 0.0) stays open water with no floating ice slab.
    sw.planet.ocean.seaIce.assign(n, 0.0f);
    const SphereStart openStart = findSphereStart(sw, std::nullopt, WorldFloor, nullptr, targetDir);
    expect(openStart.feet[1] < sw.planet.ocean.seaLevel,
           "Warm open deep ocean without sea ice must retain swimming spawn height");

    // End-to-end Game boot, voxel streaming, collider settle & dry standing on frozen deep ocean.
    core::Workers workers(std::max(1u, std::thread::hardware_concurrency()));
    planet::Planet frozenL5 = planet::evolveStandardPlanet(77, 1.0e6, &workers);
    const auto& g5 = *frozenL5.grid;
    const size_t n5 = size_t(g5.cells);
    frozenL5.state.magmaOceanClosed = true;
    frozenL5.crust.magmaShare.assign(n5, 0.0f);
    frozenL5.crust.basement.assign(n5, petrology::Basement::Oceanic);
    frozenL5.lid.solidLid.assign(n5, 80'000.0f);
    frozenL5.topography.elevation.assign(n5, -3000.0f);
    frozenL5.crust.felsic.assign(n5, 0.0);
    frozenL5.crust.sediment.assign(n5, 0.0);
    frozenL5.crust.basaltSediment.assign(n5, 0.0);
    frozenL5.climate.surfaceKelvin = 225.0;
    frozenL5.climate.temperature.assign(n5, 225.0f);
    frozenL5.ocean.seaLevel = 0.0;
    frozenL5.ocean.salinity = 35.0;
    frozenL5.ocean.seaSurfaceTemp.assign(n5, 270.0f);
    frozenL5.ocean.oceanSalinity.assign(n5, 35.0f);
    frozenL5.ocean.oceanWet.assign(n5, 1);
    frozenL5.ocean.oceanMask.assign(n5, 1.0f);
    frozenL5.ocean.marinePoolLevel.assign(n5, ocean::DryWaterLevel);
    frozenL5.ocean.marineCellM3.resize(n5);
    double totalMarine5 = 0.0;
    for (size_t i = 0; i < n5; ++i) {
        frozenL5.ocean.marineCellM3[i] = 3000.0 * g5.area[i];
        totalMarine5 += frozenL5.ocean.marineCellM3[i];
    }
    frozenL5.ocean.surfaceWater = totalMarine5;
    frozenL5.hydrology.freshwaterLevel.assign(n5, ocean::DryWaterLevel);
    frozenL5.ice.thicknessM.assign(n5, 0.0f);
    frozenL5.ocean.seaIce.assign(n5, 1.0f);
    frozenL5.landform.reset();

    PlanetOptions opts{};
    opts.seed = 77;
    opts.age = frozenL5.time + frozenL5.pendingYears;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    opts.landingSphere = g5.centre[0];
    Game game(opts, &frozenL5);
    expect(game.spawn[1] > 0.0, "Game frozen-ocean spawn must start above seaLevel");

    Command cmd{};
    cmd.active = true;
    cmd.elapsed = 1.0 / 60.0;
    cmd.direction = {0, 0, -1};
    Frame frame{};
    for (int i = 0; i < 400; ++i) {
        frame = advance(game, cmd);
        if (frame.streamingReady) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    expect(frame.streamingReady, "Frozen-ocean Game session must finish streaming sea-ice chunks & colliders");
    for (int i = 0; i < 60; ++i) frame = advance(game, cmd);
    const Position gameFeet = game.physics.feet();
    expect(frame.onGround && game.physics.onGround() && gameFeet[1] > 0.0
               && frame.groundSubstrate == Material::Ice && !frame.waterDepth.has_value(),
           "Game player landed on frozen deep ocean must stand dry above seaLevel on solid Material::Ice");
}

} // namespace

void testWorld() {
    sparseTerrain();
    independentTroughsAndVoid();
    damAndDisplacement();
    roofedPipe();
    remoteCatch();
    saturatedImpactSpreadsSideways();
    weakBearingFails();
    contactsAndSediment();
    coastalSwash();
    activeGlobalEventFrameProjection();
    frozenOceanSpawnAndSeaIceCollision();
    std::cout << "world: passed (incl. frozenOceanSpawnAndSeaIceCollision)\n";
}
