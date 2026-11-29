#include "granular/type/Sand.hpp"
#include "physics/fn/DebrisMass.hpp"
#include "physics/service/JoltRuntime.hpp"
#include "structure/type/Collapse.hpp"

#include "Expect.hpp"

#include <cmath>

using namespace derivean;

namespace {

VoxelWorld loadedWorld() {
    VoxelWorld world;
    world.streamed.emplace();
    for (int x = -2; x <= 2; ++x)
        for (int y = -2; y <= 3; ++y)
            for (int z = -2; z <= 2; ++z) world.streamed->loaded.insert({x, y, z});
    return world;
}

void supportLimits() {
    for (const bool chipped : {false, true}) {
        auto world = loadedWorld();
        fillBox(world, {{8, 8, 8}, {24, 24, 24}}, Material::Basalt);
        if (chipped) removeVoxel(world, {23, 23, 23});
        setVoxel(world, {6, 9, 10}, Material::Bedrock);
        setVoxel(world, {7, 9, 10}, Material::Basalt);
        auto cut = carve(world, {7, 9, 10}, 1, BrushShape::Cube);
        const auto result = collapse(world, cut);
        const double mass = (4096 - chipped) * double(materialInfo(Material::Basalt).density) * VoxelVolume;
        expect(result.pieces.size() == 1 && result.pieces.front().mass == mass,
               "A disconnected cube falls on either side of the former voxel cutoff");
    }
    for (int length : {31, 32}) {
        auto world = loadedWorld();
        fillBox(world, {{8, 48 - length, 8}, {9, 49, 9}}, Material::Basalt);
        setVoxel(world, {8, 49, 8}, Material::Bedrock);
        auto cut = carve(world, {8, 48, 8}, 1, BrushShape::Cube);
        const auto result = collapse(world, cut);
        expect(result.pieces.size() == 1 && result.pieces.front().voxels.extent.y == length,
               "A cut hanging column cannot anchor itself by reaching below the cut");
    }
}

void retryOnKnownBoundary() {
    for (bool skyOnly : {false, true}) {
        auto world = loadedWorld();
        const Cell seed = skyOnly ? Cell{10, 31, 10} : Cell{31, 10, 10};
        const Cell missing = skyOnly ? Cell{0, 1, 0} : Cell{1, 0, 0};
        const Cell brace = seed - Cell{1, 0, 0};
        world.streamed->loaded.erase(missing);
        setVoxel(world, brace - Cell{1, 0, 0}, Material::Bedrock);
        setVoxel(world, brace, Material::Basalt);
        setVoxel(world, seed, Material::Basalt);
        auto cut = carve(world, brace, 1, BrushShape::Cube);
        CollapseQueue queue;
        auto result = collapse(world, cut, &queue);
        expect(result.pieces.empty() && queue.waiting.contains(seed), "Unknown chunk postpones the support decision");
        if (skyOnly) world.streamed->sky[{0, 0, 0}] = 1;
        else loadChunk(world, ChunkVoxels{.key = missing});
        std::vector<Cell> changed;
        result = retryCollapse(world, changed, queue);
        expect(queue.waiting.empty() && changed.size() == 1 && changed.front() == seed && result.pieces.size() == 1,
               "Retry dislodges the voxel when either chunk data or sky proves the gap");
    }
}

void weakBearingsAndMass() {
    for (bool unresolvedBase : {false, true}) {
        auto world = loadedWorld();
        fillBox(world, {{-40, 0, -2}, {41, 1, 3}}, Material::Basalt);
        if (unresolvedBase) fillBox(world, {{0, -64, 0}, {1, 0, 1}}, Material::Basalt);
        else setVoxel(world, {0, 0, 0}, Material::Bedrock);
        fillBox(world, {{-1, 6, -1}, {2, 8, 2}}, Material::Basalt);
        fillBox(world, {{0, 1, 0}, {1, 6, 1}}, Material::Leaf);
        fillBox(world, {{1, 1, 0}, {2, 6, 1}}, Material::Timber);
        auto cut = carve(world, {1, 5, 0}, 1, BrushShape::Cube);
        CollapseQueue queue;
        const auto result = collapse(world, cut, &queue);
        expect(result.pieces.size() == 1 && result.pieces.front().mass == 18 * materialInfo(Material::Basalt).density * VoxelVolume,
               "A weak contact cannot hold the slab even when more foundation may exist beyond the loaded region");
        expect(result.loose.size() == 5, "Crushed leaves remain in the mass ledger");
        for (const auto& [cell, material] : result.loose) expect(material == Material::Leaf, "Crushing preserves material identity");
    }
}

void slopeAndDistalCut() {
    for (const Material material : {Material::Sand, Material::Till}) {
        auto world = loadedWorld();
        const std::array support{7, 6, 6, 5, 5};
        for (int x = 0; x < int(support.size()); ++x)
            fillBox(world, {{x, 0, 0}, {x + 1, support[size_t(x)] + 1, 1}}, Material::Basalt);
        setVoxel(world, {0, 8, 0}, material);
        for (Cell wall : {Cell{-1, 8, 0}, Cell{0, 8, -1}, Cell{0, 8, 1}}) setVoxel(world, wall, Material::Basalt);
        SandState sand;
        std::vector<Cell> initial{{0, 8, 0}};
        releaseSand(sand, world, initial);
        expect(sand.grains.empty(), "Slope of two in four is stable for sand and till");
        auto cut = carve(world, {4, 5, 0}, 1, BrushShape::Cube);
        releaseSand(sand, world, cut);
        expect(sand.grains.size() == (material == Material::Sand ? 1 : 0),
               "Distal cut makes a three-in-four slope unstable for sand but stable for till");
    }
}

void depositsAndPile() {
    auto world = loadedWorld();
    fillBox(world, {{-12, 0, -12}, {13, 1, 13}}, Material::Basalt);
    fillBox(world, {{4, 1, -3}, {5, 38, 4}}, Material::Basalt);
    WaterState water;
    SandState sand;
    sand.grains.push_back({cellCenter({1, 20, 0}), {2, 0, 0}, Material::Sand});
    std::vector<Cell> changed;
    for (int i = 0; i < 240; ++i) stepSand(sand, world, water, 1.0 / 120.0, changed);
    expect(sand.grains.empty() && changed.size() == 1 && changed.front().y == 1, "Glancing wall hit settles only on the floor");

    for (int n = 0; n < 20; ++n) {
        const std::array drop{Cell{-4, 24, -4}};
        scatterSand(sand, drop);
        for (int i = 0; i < 120; ++i) stepSand(sand, world, water, 1.0 / 120.0, changed);
    }
    for (int i = 0; i < 1440; ++i) stepSand(sand, world, water, 1.0 / 120.0, changed);
    const auto all = sampleWorld(world, {{-12, 1, -12}, {13, 24, 13}});
    expect(std::count(all.cells.begin(), all.cells.end(), Material::Sand) == 21 && sand.grains.empty() && !sand.escaped,
           "A poured pile settles while preserving all its grains");
    expect(materialAt(world, {-4, 8, -4}) == Material::Air, "A point source cannot build a vertical sand tower");
}

void heterogeneousDebris() {
    constexpr Bounds body{{0, 8, 0}, {8, 9, 4}}, base{{3, 0, 0}, {5, 8, 4}};
    Voxels shape(body), support(base);
    double mass = 0.0, moment = 0.0;
    for (int x = 0; x < 8; ++x) {
        const Material material = x < 4 ? Material::Timber : Material::IronFormation;
        for (int z = 0; z < 4; ++z) shape[{x, 8, z}] = material;
        const double kg = 4 * materialInfo(material).density * VoxelVolume;
        mass += kg;
        moment += kg * (x + 0.5) * VoxelSize;
    }
    const auto physical = debrisMassProperties(shape, float(mass));
    expect(std::abs(physical.center.GetX() - moment / mass) < 1e-7 && physical.center.GetX() > 0.625,
           "The debris center of mass is weighted by material density");
    const double timber = 16.0 * materialInfo(Material::Timber).density * VoxelVolume;
    const double iron = mass - timber;
    const double center = moment / mass;
    const double sharedMoment = (0.5 * 0.5 + VoxelSize * VoxelSize) / 12.0;
    const double inertia = mass * sharedMoment + timber * (0.25 - center) * (0.25 - center)
        + iron * (0.75 - center) * (0.75 - center);
    expect(std::abs(physical.properties.mInertia.GetColumn4(2).GetZ() - inertia) < 1e-6,
           "The debris moment of inertia equals the sum of the two material prisms");
    std::fill(support.cells.begin(), support.cells.end(), Material::Basalt);
    JoltRuntime physics;
    physics.returnPlayer({20, 0, 20});
    physics.addTerrain(support);
    const auto id = physics.addDebris({std::move(shape), float(mass), 0.7f});
    expect(std::abs(physics.pose(id).position[1] - 1.0) < 1e-7, "The collision center offset preserves the mesh origin");
    PlayerMove player;
    player.mode = PlayerMove::Mode::Hold;
    for (int i = 0; i < 180; ++i) physics.movePlayer(1.0f / 120.0f, player);
    expect(physics.pose(id).position[1] < 0.5, "Density-weighted debris tips off the support in Jolt");
}

} // namespace

void testVoxelSolids() {
    supportLimits();
    retryOnKnownBoundary();
    weakBearingsAndMass();
    slopeAndDistalCut();
    depositsAndPile();
    heterogeneousDebris();
}
