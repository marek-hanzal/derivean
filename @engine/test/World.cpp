// Cohesive voxel-world, contact, sediment and water regression scenes (about 260 lines).
#include "game/type/Frame.hpp"
#include "game/type/Game.hpp"
#include "game/type/Player.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "granular/type/Sand.hpp"
#include "ocean/constant/SeaLevel.hpp"
#include "particles/type/VoxelContact.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "planet/fn/Planet.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "planet/type/World.hpp"
#include "terrain/fn/BuildHorizonMesh.hpp"
#include "terrain/fn/Terrain.hpp"
#include "terrain/type/Column.hpp"
#include "terrain/type/TerrainBreakdown.hpp"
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

void liveCascadeWiringAndHorizonLod() {
    core::Workers workers(std::max(1u, std::thread::hardware_concurrency()));
    planet::Planet land = planet::evolveStandardPlanet(1401, 1.0e6, &workers);
    const auto& g = *land.grid;
    const size_t n = size_t(g.cells);
    land.state.magmaOceanClosed = true;
    land.crust.magmaShare.assign(n, 0.0f);
    land.crust.basement.assign(n, petrology::Basement::Craton);
    land.lid.solidLid.assign(n, 90'000.0f);
    land.topography.elevation.resize(n);
    land.crust.felsic.resize(n);
    land.crust.basalt.resize(n);
    land.crust.sediment.resize(n);
    land.crust.basaltSediment.assign(n, 0.0);
    land.climate.surfaceKelvin = 286.0;
    land.climate.temperature.assign(n, 286.0f);
    land.climate.precipitation.assign(n, 1.1f);
    land.ocean.seaLevel = 0.0;
    land.ocean.salinity = 35.0;
    land.ocean.surfaceWater = 0.0;
    land.ocean.oceanWet.assign(n, 0);
    land.ocean.oceanMask.assign(n, 0.0f);
    land.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    land.ocean.marineCellM3.assign(n, 0.0);
    land.ocean.seaIce.assign(n, 0.0f);
    land.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    land.hydrology.riverDischarge.assign(n, 2.0e8f);
    land.ice.thicknessM.assign(n, 0.0f);
    land.landform.reset();
    for (size_t i = 0; i < n; ++i) {
        const double elev = 420.0 + 180.0 * g.centre[i].z;
        land.topography.elevation[i] = float(elev);
        land.crust.felsic[i] = 28'000.0 * g.area[i];
        land.crust.basalt[i] = 8'000.0 * g.area[i];
        land.crust.sediment[i] = 3.5 * g.area[i];
    }

    const geometry::Vec3 startDir = geometry::normalized({0.65, 0.55, 0.52});
    const geometry::Vec3 teleportDir = geometry::normalized({-0.62, -0.58, 0.53});

    PlanetOptions opts{};
    opts.seed = 1401;
    opts.age = land.time + land.pendingYears;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    opts.landingSphere = startDir;
    Game game(opts, &land);

    expect(game.cascade != nullptr && game.nature.sphere.cascade.get() == game.cascade.get(),
           "Landed Game must own CascadeCacheService and attach it to planet::World::cascade");
    expect(game.cascade->hasReadyTile(game.anchor.up, geomorphology::CascadeTier::Region)
               && game.cascade->hasReadyTile(game.anchor.up, geomorphology::CascadeTier::Local)
               && game.cascade->hasReadyTile(game.anchor.up, geomorphology::CascadeTier::Site),
           "Landed Game must synchronously populate Region -> Local -> Site cascade tiles");

    const auto centerSample = game.cascade->sampleCascade(game.anchor.up);
    expect(centerSample.valid && std::isfinite(centerSample.elevationM),
           "Live CascadeCacheService::sampleCascade must return a valid sample at landing site");

    // Verify TerrainBreakdown layer-sum identity (<= 1e-9 m) and live cascade refinement across offsets.
    double maxBreakdownErr = 0.0;
    double maxAbsCascadeDelta = 0.0;
    bool sawCascadeLith = false;
    const std::array<std::pair<double, double>, 12> offsets{{
        {0.0, 0.0}, {120.0, 80.0}, {-180.0, 140.0}, {260.0, -210.0},
        {420.0, 310.0}, {-350.0, -290.0}, {1800.0, 1200.0}, {-2400.0, 1900.0},
        {6500.0, -4200.0}, {18000.0, 11000.0}, {-32000.0, 24000.0}, {52000.0, -38000.0},
    }};
    for (const auto& [ox, oz] : offsets) {
        const geometry::Vec3 u = geometry::normalized(
            game.anchor.up * game.anchor.radius + game.anchor.east * ox + game.anchor.south * oz);
        terrain::TerrainBreakdown bdLive{};
        terrain::TerrainBreakdown bdPlain{};
        const terrain::TerrainColumn colLive = planet::samplePlanetTerrain(
            game.nature.sphere, u, nullptr, 0.0, &bdLive);
        const terrain::TerrainColumn colPlain = planet::samplePlanetTerrain(
            game.nature.sphere.planet, u, nullptr, 0.0, nullptr, &bdPlain);
        expect(bdPlain.cascadeDeltaM == 0.0, "Null cascade provider must leave cascadeDeltaM at 0");
        const double sumLive = bdLive.macroElevationM + bdLive.landformDFelsicM + bdLive.landformDBasaltM
                             + bdLive.landformDCoverM + bdLive.impactOffsetM + bdLive.glacierIceM
                             + bdLive.volcanicDepositOffsetM + bdLive.cascadeDeltaM;
        const double err = std::abs(sumLive - bdLive.finalGroundM);
        maxBreakdownErr = std::max(maxBreakdownErr, err);
        maxAbsCascadeDelta = std::max(maxAbsCascadeDelta, std::abs(bdLive.cascadeDeltaM));
        if (colLive.cascadeLithology != Material::Air) sawCascadeLith = true;
        expect(err <= 1.0e-9 && std::abs(bdLive.finalGroundM - colLive.ground) <= 1.0e-9,
               "TerrainBreakdown with live cascade must satisfy sum(layers) + cascadeDeltaM == finalGroundM <= 1e-9 m");
        expect(std::abs((colLive.ground - colPlain.ground) - bdLive.cascadeDeltaM) <= 1.0e-9,
               "Live cascade elevation delta must match colLive.ground - colPlain.ground");
    }
    expect(maxAbsCascadeDelta > 1.0e-3 && sawCascadeLith,
           "Live cascade tiles must visibly refine elevation and propagate surface lithology");

    // Verify Column.cpp voxel generation consumes live cascade samples cleanly.
    ColumnRequest colReq{0, 0, 1, 1, game.anchor, true, 0, -1, game.world.voidLevel, false, {}, {}, game.cascade};
    const ColumnResult colRes = generateColumn(*game.nature.planetSnapshot, colReq);
    size_t totalOccupied = 0;
    for (const ColumnChunk& ch : colRes.chunks) totalOccupied += ch.voxels.occupied;
    expect(!colRes.chunks.empty() && totalOccupied > 0,
           "generateColumn with live cascade must materialize occupied terrain voxels");

    // Verify BuildHorizonMesh (114 km distant LOD) consumes live cascade and differs from bare parent mesh.
    HorizonMeshConfig hCfg{};
    hCfg.ringCount = 6;
    hCfg.cellsPerHalfRing = 8;
    const HorizonMeshData meshLive = buildHorizonMesh(
        *game.nature.planetSnapshot, game.anchor, 0.0, 0.0, hCfg, game.cascade.get());
    const HorizonMeshData meshPlain = buildHorizonMesh(
        *game.nature.planetSnapshot, game.anchor, 0.0, 0.0, hCfg, nullptr);
    expect(!meshLive.empty() && meshLive.vertices.size() == meshPlain.vertices.size(),
           "Cascade-backed horizon mesh must preserve exact topology and vertex count");
    double maxVertDelta = 0.0;
    for (size_t i = 0; i < meshLive.vertices.size(); ++i) {
        for (int c = 0; c < 3; ++c) {
            expect(std::isfinite(meshLive.vertices[i].pos[size_t(c)]), "Horizon vertex position must be finite");
        }
        maxVertDelta = std::max(maxVertDelta, std::abs(double(meshLive.vertices[i].pos[1]) - double(meshPlain.vertices[i].pos[1])));
    }
    expect(maxVertDelta > 1.0e-3,
           "Live cascade must feed real refined relief into distant 3D horizon LOD vertices");

    // Verify Game::advance publishes horizon mesh and teleport reprioritizes cascade + bumps cascadeRevision.
    Command cmd{};
    cmd.active = true;
    cmd.elapsed = 1.0 / 60.0;
    cmd.direction = {0, 0, -1};
    Frame frame{};
    for (int i = 0; i < 120; ++i) {
        frame = advance(game, cmd);
        if (frame.horizonMesh && frame.horizonMeshRevision > 0) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    expect(frame.horizonMesh != nullptr && frame.horizonMeshRevision > 0
               && frame.regionReady && frame.localReady && frame.siteReady,
           "Landed Game must publish cascade-backed HorizonMeshData and report Region/Local/Site ready");

    const uint64_t revBefore = game.cascadeRevision;
    const uint64_t focusBefore = game.cascade->stats().focusGeneration;
    const uint64_t horizonRevBefore = frame.horizonMeshRevision;

    Command tp = cmd;
    tp.teleportSphere = teleportDir;
    frame = advance(game, tp);
    expect(game.cascadeRevision > revBefore, "Teleport must bump Game::cascadeRevision");
    expect(game.cascade->stats().focusGeneration > focusBefore,
           "Teleport must reprioritize CascadeCacheService focusGeneration");
    expect(game.cascade->hasReadyTile(teleportDir, geomorphology::CascadeTier::Region)
               && game.cascade->hasReadyTile(teleportDir, geomorphology::CascadeTier::Local)
               && game.cascade->hasReadyTile(teleportDir, geomorphology::CascadeTier::Site),
           "Teleport must populate ready Region -> Local -> Site cascade tiles at the new landing zone");

    for (int i = 0; i < 120; ++i) {
        frame = advance(game, cmd);
        if (frame.horizonMesh && frame.horizonMeshRevision > horizonRevBefore) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    expect(frame.horizonMesh != nullptr && frame.horizonMeshRevision > horizonRevBefore,
           "Teleport must trigger an async distant HorizonMeshData rebuild against the new cascade tiles");
}

void crossBorderSiteTilePublicationRebuildsLoadedVoxels() {
    core::Workers workers(std::max(1u, std::thread::hardware_concurrency()));
    planet::Planet land = planet::evolveStandardPlanet(1420, 1.0e6, &workers);
    const auto& g = *land.grid;
    const size_t n = size_t(g.cells);
    land.state.magmaOceanClosed = true;
    land.crust.magmaShare.assign(n, 0.0f);
    land.crust.basement.assign(n, petrology::Basement::Orogen);
    land.lid.solidLid.assign(n, 100'000.0f);
    land.topography.elevation.resize(n);
    land.crust.felsic.resize(n);
    land.crust.basalt.resize(n);
    land.crust.sediment.resize(n);
    land.crust.basaltSediment.assign(n, 0.0);
    land.climate.surfaceKelvin = 286.0;
    land.climate.temperature.assign(n, 286.0f);
    land.climate.precipitation.assign(n, 1.3f);
    land.ocean.seaLevel = 0.0;
    land.ocean.salinity = 35.0;
    land.ocean.surfaceWater = 0.0;
    land.ocean.oceanWet.assign(n, 0);
    land.ocean.oceanMask.assign(n, 0.0f);
    land.ocean.marinePoolLevel.assign(n, ocean::DryWaterLevel);
    land.ocean.marineCellM3.assign(n, 0.0);
    land.ocean.seaIce.assign(n, 0.0f);
    land.hydrology.freshwaterVolume = 0.0;
    land.hydrology.freshwaterCellM3.assign(n, 0.0);
    land.hydrology.freshwaterLevel.assign(n, ocean::DryWaterLevel);
    land.hydrology.riverDischarge.assign(n, 4.0e7f);
    land.ledger.waterInventory = 0.0;
    land.riverWater.reset();
    land.ice.thicknessM.assign(n, 0.0f);
    land.landform.reset();
    land.tectonics.fabric.cells.resize(n);

    // Pick a Site-tile border between siteA and its neighbour siteB on face 0.
    const geometry::TileKey siteA{0u, uint8_t(geometry::SiteLevel), 4096u, 4096u};
    const geometry::TileKey siteB{0u, uint8_t(geometry::SiteLevel), 4097u, 4096u};
    const geometry::TileBounds bA = geometry::tileBounds(siteA);
    const double etaMid = 0.5 * (bA.etaMin + bA.etaMax);
    const geometry::Vec3 borderDir = geometry::faceXiEtaToUnit(0u, bA.xiMax, etaMid);
    const geometry::Vec3 centerA = geometry::tileCenterUnit(siteA);
    const geometry::Vec3 intoA = geometry::normalized(centerA - borderDir * geometry::dot(centerA, borderDir));
    // Place the player ~6 m inside siteA so loaded voxel columns (36 m radius) straddle into siteB.
    const geometry::Vec3 startDir = geometry::normalized(borderDir + intoA * (6.0 / geometry::PlanetRadius));
    expect(geometry::tileKeyForUnitDir(startDir, uint8_t(geometry::SiteLevel)) == siteA,
           "Landing point must sit strictly inside siteA near the siteA/siteB border");

    const geometry::Vec3 strikeRef = geometry::normalized(geometry::cross({0.0, 0.0, 1.0}, borderDir));
    for (size_t i = 0; i < n; ++i) {
        land.topography.elevation[i] = float(1400.0 + 120.0 * g.centre[i].z);
        land.crust.felsic[i] = 40'000.0 * g.area[i];
        land.crust.basalt[i] = 10'000.0 * g.area[i];
        land.crust.sediment[i] = 4.0 * g.area[i];
        auto& cf = land.tectonics.fabric.cells[i];
        cf.regime = tectonics::TectonicRegime::CollisionalOrogen;
        cf.principalAxis = strikeRef;
        cf.anisotropy = 0.8f;
        cf.cumulativeExhumationM = 3200.0f;
    }

    PlanetOptions opts{};
    opts.seed = 1420;
    opts.age = land.time + land.pendingYears;
    opts.cubeReach = 64;
    opts.checkpointPublished = true;
    opts.landingSphere = startDir;
    Game game(opts, &land);

    // Swap in a deterministic zero-background-thread CascadeCacheService with ONLY siteA ready
    // (simulating the exact moment before neighbouring siteB finishes in the background).
    if (game.cascade) game.cascade->stop();
    CascadeCacheConfig detCfg{};
    detCfg.maxDiskBytes = 0u;
    detCfg.backgroundThreads = 0u;
    game.cascade = std::make_shared<CascadeCacheService>(detCfg);
    game.nature.sphere.cascade = game.cascade;
    (void)game.cascade->buildLandingStack(game.anchor.up, game.cascadeSource, &workers);
    game.cascadeRevision = game.cascade->cascadeRevision();
    game.lastPlayerSiteTile = game.cascade->tryGetActiveTile(game.anchor.up, geomorphology::CascadeTier::Site).get();
    resetStream(game.stream, game.world, ++game.anchorEpoch);

    Command cmd{};
    cmd.active = false;
    cmd.elapsed = 1.0 / 60.0;
    cmd.direction = {0, 0, -1};
    for (int i = 0; i < 200; ++i) {
        (void)advance(game, cmd);
        if (game.stream.missing == 0 && game.stream.flying == 0 && !game.stream.columns.empty()) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }

    // Locate an already-loaded voxel column across the border inside siteB.
    Cell crossCol{};
    geometry::Vec3 crossColDir{};
    bool foundCross = false;
    for (const auto& [col, state] : game.stream.columns) {
        if (!state.resolved) continue;
        const double cx = (double(col.x) + 0.5) * ChunkMeters;
        const double cz = (double(col.z) + 0.5) * ChunkMeters;
        const geometry::Vec3 u = geometry::normalized(
            game.anchor.up * game.anchor.radius + game.anchor.east * cx + game.anchor.south * cz);
        if (geometry::tileKeyForUnitDir(u, uint8_t(geometry::SiteLevel)) == siteB) {
            crossCol = col;
            crossColDir = u;
            foundCross = true;
            break;
        }
    }
    expect(foundCross, "Streamed columns around near-border player must include a loaded column inside neighbouring siteB");
    expect(!game.cascade->hasReadyTile(crossColDir, geomorphology::CascadeTier::Site),
           "Neighbouring siteB must not yet be ready before background publication");

    auto topSolidAltitudeAt = [&](Cell col) -> double {
        const auto it = game.stream.columns.find(col);
        if (it == game.stream.columns.end()) return -1e9;
        const int vx = col.x * ChunkSide + ChunkSide / 2;
        const int vz = col.z * ChunkSide + ChunkSide / 2;
        const int maxVy = (it->second.high + 1) * ChunkSide;
        const int minVy = it->second.low * ChunkSide;
        for (int vy = maxVy; vy >= minVy; --vy) {
            if (materialAt(game.world, {vx, vy, vz}) != Material::Air) return double(vy + 1) * double(VoxelSize);
        }
        return -1e9;
    };

    const uint64_t colRevBefore = game.stream.columns.at(crossCol).cascadeRevision;
    const double expectedBefore = planet::samplePlanetTerrain(game.nature.sphere, crossColDir).ground;
    const double voxelBefore = topSolidAltitudeAt(crossCol);
    expect(std::abs(voxelBefore - expectedBefore) <= 2.0 * double(VoxelSize) + 0.5,
           "Loaded cross-border column must initially match pre-siteB surface");

    // Publish neighbouring siteB while player remains strictly on siteA (lastPlayerSiteTile unchanged!).
    (void)game.cascade->buildLandingStack(crossColDir, game.cascadeSource, &workers);
    expect(game.cascade->hasReadyTile(crossColDir, geomorphology::CascadeTier::Site),
           "Neighbouring siteB must now be published in CascadeCacheService");
    const uint64_t publishedRev = game.cascade->cascadeRevision();
    const double expectedAfter = planet::samplePlanetTerrain(game.nature.sphere, crossColDir).ground;

    // Advance Game until the invalidated cross-border columns finish rebuilding.
    for (int i = 0; i < 200; ++i) {
        (void)advance(game, cmd);
        if (game.cascadeRevision == publishedRev && refreshedTerrain(game.stream) && game.stream.flying == 0) break;
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }

    const Position feetNow = game.physics.feet();
    const geometry::Vec3 playerDir = geometry::normalized(
        game.anchor.up * game.anchor.radius + game.anchor.east * feetNow[0] + game.anchor.south * feetNow[2]);
    expect(geometry::tileKeyForUnitDir(playerDir, uint8_t(geometry::SiteLevel)) == siteA,
           "Player must remain on siteA while neighbouring siteB publishes");
    expect(game.stream.columns.at(crossCol).cascadeRevision >= publishedRev
               && game.stream.columns.at(crossCol).cascadeRevision > colRevBefore,
           "Publishing neighbouring siteB must invalidate and rebuild intersecting loaded columns");
    const double voxelAfter = topSolidAltitudeAt(crossCol);
    expect(std::abs(voxelAfter - expectedAfter) <= 2.0 * double(VoxelSize) + 0.5,
           "Rebuilt cross-border voxel column must match the newly published siteB surface");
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
    liveCascadeWiringAndHorizonLod();
    crossBorderSiteTilePublicationRebuildsLoadedVoxels();
    std::cout << "world: passed (incl. frozenOceanSpawnAndSeaIceCollision, liveCascadeWiringAndHorizonLod, crossBorderSiteTilePublicationRebuildsLoadedVoxels)\n";
}
