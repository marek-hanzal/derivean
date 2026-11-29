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

void thermalCoverAndViscousLava() {
    // 1. Per-voxel thermal encoding round-trips and packs cleanly into mesh material bits 8..13.
    const uint8_t hotCode = encodeThermal(1480.0);
    const uint8_t coolCode = encodeThermal(920.0);
    expect(hotCode > coolCode && coolCode > 0 && std::abs(decodeThermal(hotCode) - 1480.0) <= 12.0,
           "Per-voxel thermal code quantizes [500..1802 K] monotonically within ~10.5 K");
    expect(encodeThermal(300.0) == 0 && decodeThermal(0) == 0.0,
           "Ambient temperatures below 500 K encode as 0 (unheated)");

    VoxelWorld world;
    const Material moltenBasalt = sim::moltenMaterial(Material::Basalt);
    const Cell a{4, 4, 4}, b{5, 4, 4};
    setVoxel(world, a, Material::Basalt);
    setVoxel(world, b, Material::Basalt);
    setCover(world.cover, a, {moltenBasalt, 10, hotCode});
    setThermal(world.thermal, b, coolCode);

    const FaceMesh faces = meshTerrainChunk(world, chunkOf(a));
    bool foundHotTop = false, foundHotLip = false, foundCoolVoxel = false;
    for (size_t i = 0; i < faces.size(); i += FaceWords) {
        const uint16_t matWord = uint16_t(faces[i + 7]);
        const Material mat = Material(matWord & 0xffu);
        const uint8_t therm = uint8_t((matWord >> 8) & 0x3fu);
        const uint16_t cov = uint16_t(faces[i + 8]) & 0xff00u;
        if (faces[i] == 1 && mat == moltenBasalt && therm == hotCode && cov == coverFace(0, 10)) foundHotTop = true;
        if (faces[i] == 0 && mat == moltenBasalt && therm == hotCode && cov == coverFace(0, 10)) foundHotLip = true;
        if (faces[i] == 1 && mat == Material::Basalt && therm == coolCode && cov == 0) foundCoolVoxel = true;
    }
    expect(foundHotTop && foundHotLip && foundCoolVoxel,
           "Mesher packs 6-bit per-voxel thermal codes onto molten 1/16 cover tops, exposed lips, and cooling voxels");

    // Cold cover (e.g. Snow) over a warm voxel does not inherit the underlying voxel's blackbody glow;
    // quenched solid Basalt crust over molten Basalt stays visible via coverSupportedBy.
    const Cell c{6, 4, 4}, d{7, 4, 4};
    setVoxel(world, c, Material::Basalt);
    setThermal(world.thermal, c, hotCode);
    setCover(world.cover, c, {Material::Snow, 4, 0});
    setVoxel(world, d, moltenBasalt);
    setCover(world.cover, d, {Material::Basalt, 6, coolCode});
    const FaceMesh mixedFaces = meshTerrainChunk(world, chunkOf(c));
    bool snowInheritedHeat = false, foundQuenchedCrustOnMolten = false;
    for (size_t i = 0; i < mixedFaces.size(); i += FaceWords) {
        const uint16_t matWord = uint16_t(mixedFaces[i + 7]);
        const Material mat = Material(matWord & 0xffu);
        const uint8_t therm = uint8_t((matWord >> 8) & 0x3fu);
        const uint16_t cov = uint16_t(mixedFaces[i + 8]) & 0xff00u;
        if (mat == Material::Snow && therm != 0) snowInheritedHeat = true;
        if (mixedFaces[i] == 1 && mat == Material::Basalt && therm == coolCode && cov == coverFace(0, 6))
            foundQuenchedCrustOnMolten = true;
    }
    expect(!snowInheritedHeat && foundQuenchedCrustOnMolten,
           "Cold cover keeps ambient thermal=0 over warm rock while quenched solid crust remains visible on molten rock");

    // 2. Cellular 1/16 viscous lava slumps downslope conservatively and quenches to solid basalt below solidus.
    Game game;
    const Cell base = cellAt(game.physics.feet()) + Cell{2, -1, 0};
    const Cell lower = base + Cell{1, 0, 0};
    const Cell key = chunkOf(base);
    loadChunk(game.world, ChunkVoxels{key, {}, 0, 0});
    if (chunkOf(lower) != key) loadChunk(game.world, ChunkVoxels{chunkOf(lower), {}, 0, 0});
    if (chunkOf(base + Cell{0, 1, 0}) != key) loadChunk(game.world, ChunkVoxels{chunkOf(base + Cell{0, 1, 0}), {}, 0, 0});
    if (chunkOf(lower + Cell{0, 1, 0}) != key) loadChunk(game.world, ChunkVoxels{chunkOf(lower + Cell{0, 1, 0}), {}, 0, 0});
    setVoxel(game.world, base, Material::Granite);
    setVoxel(game.world, lower, Material::Granite);
    setCover(game.world.cover, base, {moltenBasalt, 10, encodeThermal(1480.0)});
    wakeLavaCell(game.viscousLava, base);

    stepViscousLava(game, 0.25, 290.0);
    const SurfaceCover afterBase = coverAt(game.world.cover, base);
    const SurfaceCover afterLower = coverAt(game.world.cover, lower);
    expect(afterLower.steps > 0 && (int(afterBase.steps) + int(afterLower.steps)) == 10,
           "Hot 1/16 molten lava slumps onto adjacent lower support while strictly conserving volume");

    // Cool below solidus -> solidifies into solid basalt, then continues cooling to thermal=0 and sleeps.
    setCover(game.world.cover, base, {moltenBasalt, 4, encodeThermal(1160.0)});
    wakeLavaCell(game.viscousLava, base);
    stepViscousLava(game, 0.25, 290.0);
    const SurfaceCover quenched = coverAt(game.world.cover, base);
    expect(quenched.steps == 4 && quenched.material == Material::Basalt && quenched.thermal > 0,
           "Molten 1/16 lava quenches below solidus into solid basalt while retaining residual thermal glow");

    for (int step = 0; step < 300 && coverAt(game.world.cover, base).thermal > 0; ++step) {
        stepViscousLava(game, 0.125, 290.0);
    }
    stepViscousLava(game, 0.125, 290.0);
    expect(coverAt(game.world.cover, base).thermal == 0 && !game.viscousLava.awake.contains(base),
           "Quenched solid lava cover continues cooling to ambient thermal=0 and retires from the awake ring");
}

void lightSixteenthGrainSettling() {
    VoxelWorld world;
    WaterState water;
    SandState sand;
    const Cell floor{6, 2, 6};
    setVoxel(world, floor, Material::Granite);
    launchSandGrain(sand, cellCenter(floor + Cell{0, 1, 0}), {0.0, -0.5, 0.0}, Material::Snow, 3);
    std::vector<Cell> landed;
    for (int i = 0; i < 30 && !sand.grains.empty(); ++i) {
        stepSand(sand, world, water, 1.0 / 60.0, landed);
    }
    expect(sand.grains.empty() && materialAt(world, floor + Cell{0, 1, 0}) == Material::Air
               && coverAt(world.cover, floor).material == Material::Snow
               && coverAt(world.cover, floor).steps == 3
               && !sand.dirtyCoverChunks.empty(),
           "A 3/16 snow grain settles into 3/16 SurfaceCover without popping a full 12.5 cm voxel");

    // Mixed-material 1/16 grain landing on existing 3/16 Snow conserves volume (5/16 total, no 16x amplification).
    launchSandGrain(sand, cellCenter(floor + Cell{0, 1, 0}), {0.0, -0.5, 0.0}, Material::Sand, 2);
    for (int i = 0; i < 30 && !sand.grains.empty(); ++i) {
        stepSand(sand, world, water, 1.0 / 60.0, landed);
    }
    expect(sand.grains.empty() && materialAt(world, floor + Cell{0, 1, 0}) == Material::Air
               && coverAt(world.cover, floor).steps == 5 && coverAt(world.cover, floor).material == Material::Sand,
           "A 2/16 sand grain landing on 3/16 snow conserves mass into 5/16 cover without spawning a full voxel");

    // First-class 1/16 Jolt collider height + 80 kg player snow footprint displacement & rim conservation.
    Game game;
    const Cell pCell = cellAt(game.physics.feet()) + Cell{0, -1, 0};
    const Cell ck = chunkOf(pCell);
    loadChunk(game.world, ChunkVoxels{ck, {}, 0, 0});
    for (int dz = -1; dz <= 1; ++dz) {
        for (int dx = -1; dx <= 1; ++dx) {
            const Cell c = pCell + Cell{dx, 0, dz};
            if (chunkOf(c) != ck) loadChunk(game.world, ChunkVoxels{chunkOf(c), {}, 0, 0});
            if (chunkOf(c + Cell{0, 1, 0}) != ck) loadChunk(game.world, ChunkVoxels{chunkOf(c + Cell{0, 1, 0}), {}, 0, 0});
            setVoxel(game.world, c, Material::Granite);
            setVoxel(game.world, c + Cell{0, 1, 0}, Material::Air);
        }
    }
    setCover(game.world.cover, pCell, {Material::Snow, 8, 0});
    const auto cit = game.world.cover.find(ck);
    const Voxels sampled = sampleWorld(game.world, chunkBounds(ck));
    const TerrainShape bareShape = terrainShape(sampled, nullptr);
    const TerrainShape coverShape = terrainShape(sampled, &cit->second);
    expect(bareShape != nullptr && coverShape != nullptr
               && coverShape->GetLocalBounds().GetSize().GetY() > bareShape->GetLocalBounds().GetSize().GetY() + 0.05f,
           "1/16 SurfaceCover generates an extruded Jolt terrain collider above the supporting voxel");

    Position feetPos = cellCenter(pCell);
    feetPos[1] += VoxelSize * 0.5 + 8.0 * CoverStepHeight;
    game.looseCover.stepDistance = 1.0;
    disturbLooseCoverByPlayer(game, feetPos, {2.0, 0.0, 0.0}, {0.0, 0.0, 0.0}, true, false, 0.0, 9.81, 0.02);
    int totalSnowSixteenths = int(coverAt(game.world.cover, pCell).steps);
    for (Cell side : std::array<Cell, 4>{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}}) {
        totalSnowSixteenths += int(coverAt(game.world.cover, pCell + side).steps);
    }
    for (const SandGrain& g : game.sand.grains) {
        if (g.material == Material::Snow) totalSnowSixteenths += int(g.sixteenths);
    }
    expect(coverAt(game.world.cover, pCell).steps < 8 && totalSnowSixteenths == 8,
           "80 kg player stepping on 8/16 fresh snow indents footprint and strictly conserves volume into rims & grains");
}

} // namespace

void testCover() {
    coverFacesFollowSurface();
    coverPromotesAndSurvivesStreaming();
    promotionKeepsAliasedOrigin();
    thermalCoverAndViscousLava();
    lightSixteenthGrainSettling();
}
