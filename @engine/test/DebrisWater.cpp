#include "game/type/Game.hpp"
#include "game/type/TerrainEdits.hpp"
#include "water/type/WaterTransfer.hpp"
#include "Expect.hpp"

#include <cmath>

using namespace derivean;

namespace {

void markTestAir(Game& game) {
    game.flying = true;
    game.physics.returnPlayer({2, 128, 0});
    game.stream.planned = true;
    game.stream.center = chunkOf(cellAt(game.physics.feet()));
    for (int y = -1; y <= 1; ++y)
        for (int z = -1; z <= 1; ++z)
            for (int x = -1; x <= 1; ++x)
                game.world.streamed->loaded.insert(game.stream.center + Cell{x, y, z});
}

void drop(Game& game, int width, Pose pose, Position velocity, Position spin = {}) {
    const Cell origin{0, 1025, 4};
    VoxelPiece slab{Voxels({origin, origin + Cell{width, 1, 1}}), 25.f, 0.5f};
    for (int x = 0; x < width; ++x) slab.voxels[origin + Cell{x, 0, 0}] = Material::Granite;
    Frame frame{};
    spawnDebrisPiece(game, frame, slab, pose, velocity, spin);
    advance(game, Command{.elapsed=0.008334, .active=true, .timeRate=0});
}

void testRotatingDebris(bool yaw) {
    Game game(PlanetOptions{.seed=42, .age=3e7, .threads=1, .cubeReach=64});
    markTestAir(game);
    const Cell wet{yaw ? 0 : -8, 1024, 4};
    seedWater(game.water, game.world, {wet, wet + Cell{1, 1, 1}}, WaterUnits);
    const double angle = yaw ? -0.1745329252 : -0.192;
    const double c = std::cos(angle), s = std::sin(angle);
    const float q = float(std::sin(angle / 2)), w = float(std::cos(angle / 2));
    constexpr double half = VoxelSize / 2;
    if (yaw) {
        // Both AABBs stop short of the pool. The 4 m slab reaches it between them.
        drop(game, 32, {{-1.985 - (2 * c + half * s), 128.1965 - half, .5625 - (half * c - 2 * s)},
                        {0, q, 0, w}}, {0, -4, 0}, {0, 42, 0});
        expect(game.waveImpulses.size() == 1 && game.waveImpulses.front().origin.x >= 0.0
                   && game.waveImpulses.front().origin.x < 0.02,
               "Turning slab must splash where the rotating tip actually contacts the pool");
    } else {
        // The dry end initially determines the AABB bottom while the wet end descends.
        drop(game, 16, {{-(c - half * s), 128.293 - (s + half * c), 0.5},
                        {0, 0, q, w}}, {}, {0, 0, 42});
        expect(game.waveImpulses.size() == 1, "Descending end must splash even if the body's minimum rises");
    }
}

void testSplashSurfaceAndOrder() {
    const Rotation aligned{0, 0, 0, 1};
    {
        Game game(PlanetOptions{.seed=42, .age=3e7, .threads=1, .cubeReach=64});
        markTestAir(game);
        seedWater(game.water, game.world, {{-3, 1024, 3}, {11, 1030, 8}}, WaterUnits);
        drop(game, 1, {{.03, 128.39, .53}, aligned}, {0, -3, 0});
        expect(game.waveImpulses.empty(), "Fully immersed debris must not splash across internal voxel boundaries");
        drop(game, 1, {{.03, 128.75, .53}, aligned}, {0, -3, 0});
        expect(game.waveImpulses.size() == 1 && game.waveImpulses.front().origin.y == 128.75,
               "Debris beginning exactly at the waterline must splash at the exposed top");
    }
    {
        Game game(PlanetOptions{.seed=42, .age=3e7, .threads=1, .cubeReach=64});
        markTestAir(game);
        for (const Cell wet : {Cell{0, 1024, 4}, Cell{2, 1024, 4}})
            seedWater(game.water, game.world, {wet, wet + Cell{1, 1, 1}}, WaterUnits);
        drop(game, 1, {{.41, 128.135, .5}, aligned}, {-42, -3, 0});
        expect(game.waveImpulses.size() == 1 && game.waveImpulses.front().origin.x >= .25
                   && game.waveImpulses.front().origin.x <= .375,
               "Equal-height pools must splash at the first contact along the trajectory");
    }
}

void testWaterInStreamedRock() {
    Game game(PlanetOptions{.seed=42, .age=3e7, .threads=1, .cubeReach=64});
    const Cell key{1, chunkOf(cellAt({0, game.spawn[1] - 40, 0})).y, 0};
    const Cell point = chunkBounds(key).min + Cell{16, 8, 16};
    const Cell aboveRoof = point + Cell{0, 8, 0};
    ChunkEdits edits;
    edits.materials.fill(uint8_t(Material::Granite));
    for (int y = 16; y < ChunkSide; ++y)
        for (int z = 0; z < ChunkSide; ++z)
            for (int x = 0; x < ChunkSide; ++x)
                edits.materials[size_t((y * ChunkSide + z) * ChunkSide + x)] = uint8_t(Material::Air);
    ColumnRequest request{.x=key.x, .z=key.z, .ticket=30, .epoch=game.anchorEpoch, .anchor=game.anchor,
                          .surface=false, .low=key.y, .high=key.y, .floorLevel=game.world.voidLevel, .mesh=false};
    request.edits.emplace_back(key.y, edits);
    game.stream.columns[{key.x, 0, key.z}].ticket = request.ticket;
    ++game.stream.flying;
    game.stream.finished->post(generateColumn(*game.nature.planetSnapshot, request));
    restoreWater(game.water, point, WaterUnits);
    game.water.budget.initial += WaterUnits;
    advance(game, Command{.timeRate=0});
    expect(materialAt(game.world, point) == Material::Granite && materialAt(game.world, aboveRoof) == Material::Air,
           "Streaming fixture must cover water with a solid roof");
    expect(waterAt(game.water, point) == 0 && waterAt(game.water, aboveRoof) == 0
               && game.water.budget.bulk == 0 && game.water.budget.infiltrated == 0
               && game.water.budget.stashed == WaterUnits && game.stashedWater.size() == 1
               && game.stashedWater.front().amount == WaterUnits,
           "Trapped projected water must remain recoverable at its original position");
}

} // namespace

void testDebrisWater() {
    testRotatingDebris(true);
    testRotatingDebris(false);
    testSplashSurfaceAndOrder();
    testWaterInStreamedRock();
}
