#include "game/type/Game.hpp"
#include "particles/type/VoxelContact.hpp"
#include "terrain/type/CoverMesh.hpp"
#include "water/type/WaterTransfer.hpp"
#include "Expect.hpp"

#include <numbers>

using namespace derivean;

namespace {

bool hasAshFace(const FaceMesh& mesh, int axis, uint16_t cover) {
    for (size_t i = 0; i < mesh.size(); i += FaceWords) {
        if (mesh[i] == axis && mesh[i + 7] == int16_t(Material::VolcanicAsh) &&
            (uint16_t(mesh[i + 8]) & 0xff00) == cover) return true;
    }
    return false;
}

void coverFacesFollowSurface() {
    VoxelWorld world;
    const Cell edge{ChunkSide - 1, 3, 7};
    const Cell beside = edge + Cell{1, 0, 0};
    setVoxel(world, edge, Material::Granite);
    setVoxel(world, beside, Material::Basalt);
    setCover(world.cover, edge, {Material::VolcanicAsh, 11});
    setCover(world.cover, beside, {Material::VolcanicAsh, 5});

    const FaceMesh faces = meshTerrainChunk(world, chunkOf(edge));
    expect(hasAshFace(faces, 1, coverFace(0, 11)), "The ash top replaces the supporting face at 11/16 of a voxel");
    expect(hasAshFace(faces, 0, coverFace(5, 11)), "The exposed lip spans only the step above the neighboring cover");
    expect(!hasAshFace(meshTerrainChunk(world, chunkOf(beside)), 0, coverFace(5, 11)),
           "The lower neighbor does not duplicate the shared lip");

    setVoxel(world, edge + Cell{0, 1, 0}, Material::Granite);
    expect(coverAt(world.cover, edge).steps == 0, "Building into a thin layer removes its exposed cover");
    setVoxel(world, beside, Material::Air);
    expect(coverAt(world.cover, beside).steps == 0, "Digging out the supporting voxel removes its cover");
}

void coverPromotesAndSurvivesStreaming() {
    Game game;
    const Cell up{0, 1, 0};
    const Cell ground{ChunkSide - 2, 24 * ChunkSide + ChunkSide - 1, 11};
    const Cell key = chunkOf(ground), column{key.x, 0, key.z};
    loadChunk(game.world, ChunkVoxels{key, {}, 0, 0});
    game.world.streamed->sky[column] = key.y + 1;
    game.stream.columns.emplace(column, StreamColumn{.resolved = true, .low = key.y, .high = key.y, .levels = {key.y}});
    setVoxel(game.world, ground, Material::Granite);
    expect(coverSurface(game, ground.x, ground.z) == ground, "Fallout resolves the actual exposed voxel");
    expect(!coverSurface(game, ground.x + ChunkSide, ground.z), "Unloaded columns cannot accept fallout");

    auto deposit = [&](Cell surface, int steps) { return depositCover(game, surface, Material::VolcanicAsh, steps); };
    expect(deposit(ground, 15) == 15 && materialAt(game.world, ground + up) == Material::Air,
           "Fifteen sixteenths leaves the air voxel free");
    expect(coverAt(game.world.cover, ground).steps == 15, "The sub-voxel deposit is stored exactly");
    expect(deposit(ground, 4) == 4 && materialAt(game.world, ground + up) == Material::VolcanicAsh,
           "Passing sixteen sixteenths materializes an ash voxel, including across a vertical chunk boundary");
    expect(coverAt(game.world.cover, ground).steps == 0 && coverAt(game.world.cover, ground + up).steps == 3,
           "Promotion consumes sixteen units once and leaves the remaining three above the new voxel");
    expect(coverSurface(game, ground.x, ground.z) == ground + up, "The promoted voxel becomes the new fallout surface");
    expect(game.edits.chunks.contains(chunkOf(ground + up)), "Full ash voxels use persistent terrain edits");

    unloadChunk(game.world, chunkOf(ground + up));
    expect(coverAt(game.world.cover, ground + up).steps == 3, "Thin cover survives regular chunk eviction");
    setVoxel(game.world, ground + up, Material::VolcanicAsh);
    expect(hasAshFace(meshTerrainChunk(game.world, chunkOf(ground + up)), 1, coverFace(0, 3)),
           "Rematerializing the supporting chunk restores the fractional geometry");

    // Same anchor isolates the stash/restore transition from terrain regeneration and basis changes.
    const auto sameAnchor = game.anchor;
    reanchorTerrainCover(game, sameAnchor);
    expect(game.world.cover.empty() && game.coverProjection.pending.contains(column), "Reanchor stashes covers in ECEF");
    game.stream.loaded.push_back({chunkOf(ground + up), 0x3f, true, false, {}});
    restoreTerrainCover(game);
    expect(coverAt(game.world.cover, ground + up).steps == 3 && game.coverProjection.pending.empty(),
           "A loaded column restores its stashed cover at the actual contact");

    const Cell wet = ground + Cell{1, 0, 0};
    setVoxel(game.world, wet, Material::Granite);
    addWater(game.water, wet + up, WaterUnits);
    expect(!coverSurface(game, wet.x, wet.z) && deposit(wet, 16) == 0,
           "Fallout cannot turn an inundated surface into a dry solid");
}

void promotionKeepsAliasedOrigin() {
    Game game;
    const auto original = game.anchor;
    auto rotated = original;
    rotated.east = (original.east + original.south) * (1.0 / std::numbers::sqrt2);
    rotated.south = (original.south - original.east) * (1.0 / std::numbers::sqrt2);
    game.anchor = rotated;
    const int y = 800;
    const Cell primary{-4, y, -1}, secondary{-4, y, 0}, merged{-3, y, 2}, up{0, 1, 0};
    const auto ecefAt = [](const sim::TangentAnchor& anchor, Cell cell) {
        const Position center = cellCenter(cell);
        return sim::localToEcef(anchor, center[0], center[1], center[2]);
    };
    const auto loadSupport = [&](Cell point) {
        const Cell key = chunkOf(point), column{key.x, 0, key.z};
        loadChunk(game.world, ChunkVoxels{key, {}, 0, 0});
        game.world.streamed->sky[column] = key.y + 1;
        game.stream.columns[column] = StreamColumn{.resolved = true, .low = key.y, .high = key.y, .levels = {key.y}};
        setVoxel(game.world, point, Material::Granite);
        game.stream.loaded.push_back({key, 0x3f, true, false, {}});
    };
    game.coverProjection.distant = {
        {ecefAt(original, primary), {Material::VolcanicAsh, 10}},
        {ecefAt(original, secondary), {Material::VolcanicAsh, 8}},
    };
    reanchorTerrainCover(game, original);
    loadSupport(merged);
    restoreTerrainCover(game);
    expect(coverAt(game.world.cover, merged).steps == 10 && game.coverProjection.projected.at(merged).size() == 2,
           "Rotated regridding shows the greater of two deposits whose original covers share a projected voxel");

    expect(depositCover(game, merged, Material::VolcanicAsh, 7) == 7 &&
               materialAt(game.world, merged + up) == Material::VolcanicAsh,
           "Fresh fallout can promote a cover after regridding");
    const auto& edits = game.localEditKeys.at(merged + up);
    expect(edits.size() == 1 &&
               sim::length(game.worldEdits.at(edits.front()).ecef - ecefAt(original, primary + up)) < 1e-7,
           "A promoted voxel inherits the consumed cover's original earth position");

    reanchorTerrainCover(game, rotated);
    restoreTerrainCover(game);
    expect(coverAt(game.world.cover, merged + up).steps == 1 && !game.coverProjection.pending.empty(),
           "A second reanchor leaves the hidden original below the promoted voxel and keeps its fresh remainder");

    game.anchor = original;
    reanchorTerrainCover(game, rotated);
    game.stream.loaded.clear();
    loadSupport(secondary);
    restoreTerrainCover(game);
    expect(coverAt(game.world.cover, secondary).steps == 8,
           "Changing back to separate projected columns restores the unconsumed original ash cover");
}

} // namespace

void testCover() {
    coverFacesFollowSurface();
    coverPromotesAndSurvivesStreaming();
    promotionKeepsAliasedOrigin();
}
