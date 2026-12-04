// Cohesive unit tests for 1/16 SurfaceCover meshing, streaming, thermal lava, moisture/mixing, 80 kg Jolt physics, and nested SWE voxel waves (717 lines).
#include "planet/fn/SurfaceContext.hpp"
#include "game/type/Game.hpp"
#include "terrain/fn/Terrain.hpp"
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
    const auto ecefAt = [](const geometry::TangentAnchor& anchor, Cell cell) {
        const Position center = cellCenter(cell);
        return geometry::localToEcef(anchor, center[0], center[1], center[2]);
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
               geometry::length(game.worldEdits.at(edits.front()).ecef - ecefAt(original, primary + up)) < 1e-7,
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
    const Material moltenBasalt = material::moltenMaterial(Material::Basalt);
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

    // Mixed-material 1/16 grain landing on existing 3/16 Snow conserves BOTH constituents & total volume (3/16 Snow + 2/16 Sand)!
    launchSandGrain(sand, cellCenter(floor + Cell{0, 1, 0}), {0.0, -0.5, 0.0}, Material::Sand, 2, 128);
    for (int i = 0; i < 30 && !sand.grains.empty(); ++i) {
        stepSand(sand, world, water, 1.0 / 60.0, landed);
    }
    const SurfaceCover mixed = coverAt(world.cover, floor);
    expect(sand.grains.empty() && materialAt(world, floor + Cell{0, 1, 0}) == Material::Air
               && mixed.steps == 5 && mixed.material == Material::Snow
               && mixed.secondary == Material::Sand && mixed.secondarySteps == 2 && mixed.moisture > 30,
           "A damp 2/16 sand grain landing on 3/16 snow preserves both snow & sand constituents and weighted moisture");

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

    // Verify JoltRuntime::aim() maps rays hitting extruded 1/16..15/16 cover tops back to supporting voxel y (not Air y+1).
    for (uint8_t steps : std::array<uint8_t, 3>{1, 8, 15}) {
        setCover(game.world.cover, pCell, {Material::Snow, steps, 0});
        const TerrainShape s = terrainShape(sampled, &cit->second);
        const JPH::BodyID bid = game.physics.addTerrain(s, chunkBounds(ck).min);
        const Position center = cellCenter(pCell);
        game.physics.returnPlayer({center[0], center[1] + 0.65, center[2]});
        const auto hit = game.physics.aim({0.0, -1.0, 0.0});
        game.physics.removeBody(bid);
        expect(hit.has_value() && hit->terrain && hit->voxel == pCell,
               "JoltRuntime::aim maps ray hits on extruded 1/16..15/16 cover back to the supporting voxel, not Air above");
    }
    setCover(game.world.cover, pCell, {Material::Snow, 8, 0});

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

void voxelWavePropagationAndMeshing() {
    VoxelWaveState st;
    st.initialized = true;
    st.hasWater = true;
    st.originX = -VoxelWaveGridSide / 2;
    st.originZ = -VoxelWaveGridSide / 2;
    st.baseY = 0;
    st.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    st.scratch = st.cells;
    for (int j = 0; j < VoxelWaveGridSide; ++j) {
        for (int i = 0; i < VoxelWaveGridSide; ++i) {
            auto& c = st.cells[size_t(j) * size_t(VoxelWaveGridSide) + size_t(i)];
            c.bedY = 0.0f;
            c.h = 1.0f;
            // Left half marine ocean, right half freshwater river mouth (tests multi-bucket optic split).
            c.flags = (i < VoxelWaveGridSide / 2) ? (1u | 2u | 4u) : 1u;
        }
    }
    // Inject a strong 80 kg wake & steep crest at center, then verify greedy 1/16 mesh & surface query.
    injectVoxelWaveWake(st, {-1.0, 1.0, 0.0}, {2.5, -3.0, 0.0}, 1.2, 0.8);
    const auto sampled = sampleVoxelWaveSurface(st, -1.0, 0.0);
    expect(sampled.has_value() && sampled->depth > 0.5 && sampled->foam > 0.05f && sampled->saline,
           "VoxelWaveField wake injection adds momentum & foam and samples exact saline water depth");

    // Add a 3D overhanging breaking "surfer" crest barrel and verify multi-bucket greedy 1/16 meshing.
    const size_t mid = size_t(VoxelWaveGridSide / 2) * size_t(VoxelWaveGridSide) + size_t(VoxelWaveGridSide / 2);
    st.cells[mid].h = 1.375f;
    st.barrels.push_back({0.0f, 1.55f, 0.0f, 2.2f, 0.4f, 0.0f, 0.25f, true, true});
    const auto mesh = meshVoxelWaveField(st);
    expect(mesh.has_value() && !mesh->empty() && mesh->buckets.size() == 2,
           "VoxelWaveField greedy-meshes 1/16 water surface, step risers, 3D barrels, and splits marine/fresh buckets");

    // Regression: deep-ocean positive wave crest (above 2.0 m virtual floor) propagates without clamping or NaN,
    // and dry interior cells remain strictly dry when their bed lowers (never conjuring phantom water).
    Game game;
    auto& gSt = game.voxelWaves;
    gSt.initialized = true;
    gSt.hasWater = true;
    gSt.originX = int(std::floor(game.physics.feet()[0] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    gSt.originZ = int(std::floor(game.physics.feet()[2] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    gSt.baseY = 0;
    gSt.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    gSt.scratch = gSt.cells;
    // Left side: calm lake-at-rest over sloped bathymetry + positive deep-water wave crest; right side: dry land.
    for (int j = 0; j < VoxelWaveGridSide; ++j) {
        for (int i = 0; i < VoxelWaveGridSide; ++i) {
            auto& c = gSt.cells[size_t(j) * size_t(VoxelWaveGridSide) + size_t(i)];
            if (i < 100) {
                const float slopeBed = -2.0f + 0.01f * float(i);
                c.bedY = slopeBed;
                c.h = 0.0f - slopeBed; // flat eta = 0.0 over sloped bathymetry
                c.flags = 1u | 2u | 4u | 8u;
            } else {
                c.bedY = 20.0f;
                c.h = 0.0f;
                c.flags = 1u;
            }
        }
    }
    const size_t crestIdx = size_t(80) * size_t(VoxelWaveGridSide) + size_t(40);
    gSt.cells[crestIdx].h += 0.8f; // +0.8 m positive crest above 2.0 m virtual floor!
    const float hBefore = gSt.cells[crestIdx].h;
    const size_t restIdx = size_t(80) * size_t(VoxelWaveGridSide) + size_t(85);
    const float etaRestBefore = gSt.cells[restIdx].bedY + gSt.cells[restIdx].h;
    // Advance 4 frames (4 * 1/30 s) and verify crest spreads, lake-at-rest holds, and dry cells stay dry.
    for (int s = 0; s < 4; ++s) {
        stepVoxelWaveField(game, 1.0 / 30.0, double(s) / 30.0);
    }
    expect(std::isfinite(gSt.cells[crestIdx].h) && gSt.cells[crestIdx].h < hBefore - 0.1f,
           "Deep-water positive crest propagates freely by gravity above VirtualFloorDepth without NaN");
    expect(std::abs((gSt.cells[restIdx].bedY + gSt.cells[restIdx].h) - etaRestBefore) < 0.01f,
           "Audusse hydrostatic reconstruction preserves lake-at-rest equilibrium over sloped bathymetry");
    const size_t dryIdx = size_t(80) * size_t(VoxelWaveGridSide) + size_t(120);
    expect(gSt.cells[dryIdx].h == 0.0f,
           "Dry interior cells never conjure phantom water when bedRow refreshes");
}

void coverMoistureAndMixingPhysics() {
    // 1. Non-destructive mixing, proportional stripping, effective wet density, and GPU bit encoding.
    const SurfaceCover base{Material::Snow, 4, 0, Material::Air, 0, 0};
    const SurfaceCover dirty = mergeSurfaceCover(base, Material::Soil, 2, 0, 120);
    expect(dirty.steps == 6 && dirty.material == Material::Snow && dirty.secondary == Material::Soil
               && dirty.secondarySteps == 2 && dirty.moisture == 40,
           "Merging 2/16 wet Soil onto 4/16 dry Snow preserves both constituents and volume-weighted moisture");
    expect(coverEffectiveDensity(dirty) > materialInfo(Material::Snow).density,
           "Mixed Snow + Soil with pore moisture increases effective bulk density");

    SurfaceCover taken{};
    const SurfaceCover left = stripSurfaceCover(dirty, 3, taken);
    expect(left.steps == 3 && taken.steps == 3
               && left.secondarySteps + taken.secondarySteps == dirty.secondarySteps
               && left.moisture == dirty.moisture && taken.moisture == dirty.moisture,
           "Stripping mixed cover strictly conserves constituent counts and pore moisture across both halves");

    const uint16_t coldWord = uint16_t(packCoverMaterialWord(dirty));
    expect(((coldWord >> 14) & 1u) == 1u && (((coldWord >> 8) & 7u) == (dirty.moisture >> 5))
               && (((coldWord >> 11) & 7u) == coverMixClass(Material::Soil)),
           "Cold mixed/wet cover packs surfaceState flag (bit 14), 3-bit moisture, and 3-bit mix class");
    const SurfaceCover hotLava = mergeSurfaceCover(dirty, material::moltenMaterial(Material::Basalt), 3, 45, 200);
    expect(hotLava.moisture == 0 && hotLava.thermal == 45,
           "Hot molten rock boils off pore moisture on contact while preserving thermal code");

    // 2. Thawing Snow + Soil mixture turns snow directly into pore water -> wet mud without losing Soil!
    Game game;
    const Cell pCell = cellAt(game.physics.feet()) + Cell{0, -1, 0};
    const Cell ck = chunkOf(pCell);
    loadChunk(game.world, ChunkVoxels{ck, {}, 0, 0});
    const Cell nbCell = pCell + Cell{1, 0, 0};
    if (chunkOf(nbCell) != ck) loadChunk(game.world, ChunkVoxels{chunkOf(nbCell), {}, 0, 0});
    setVoxel(game.world, pCell, Material::Granite);
    setVoxel(game.world, nbCell, Material::Granite);
    setCover(game.world.cover, pCell, {Material::Snow, 5, 0, Material::Soil, 2, 0});
    setCover(game.world.cover, nbCell, {Material::Sand, 4, 0, Material::Air, 0, 0});
    // Step warm sunny spring weather until snow melts out of the Snow+Soil mixture.
    for (int s = 0; s < 40; ++s) {
        stepCoverMoistureAndPhase(game, game.physics.feet(), 22.0, {1.0, 0.0, 0.0}, 0.85, 0.25);
    }
    const SurfaceCover thawed = coverAt(game.world.cover, pCell);
    expect(thawed.steps >= 2 && (thawed.material == Material::Soil || thawed.secondary == Material::Soil)
               && thawed.steps < 5 && thawed.moisture > 0,
           "Warm sunlight melts snow out of a Snow+Soil mixture while retaining Soil as wet mud");

    // 3. Step-weighted conservative capillary wicking transfers pore moisture without creating net water mass.
    setCover(game.world.cover, pCell, {Material::Sand, 6, 0, Material::Air, 0, 240});
    setCover(game.world.cover, nbCell, {Material::Sand, 6, 0, Material::Air, 0, 0});
    const int waterMassBefore = 6 * 240;
    for (int s = 0; s < 12; ++s) {
        stepCoverMoistureAndPhase(game, game.physics.feet(), 10.0, {0.0, 0.0, 0.0}, 0.0, 0.25);
    }
    const SurfaceCover pAfter = coverAt(game.world.cover, pCell);
    const SurfaceCover nbAfter = coverAt(game.world.cover, nbCell);
    const int waterMassAfter = int(pAfter.steps) * int(pAfter.moisture) + int(nbAfter.steps) * int(nbAfter.moisture);
    expect(nbAfter.moisture > 0 && waterMassAfter <= waterMassBefore,
           "Capillary wicking transfers pore moisture into a dry neighbor without creating net water mass");

    // 4. Multi-chunk fairness: a densely populated corner chunk must never starve playerChunk!
    const Cell cornerCk = ck + Cell{-2, 0, -2};
    loadChunk(game.world, ChunkVoxels{cornerCk, {}, 0, 0});
    for (int z = 0; z < 16; ++z) {
        for (int x = 0; x < 16; ++x) {
            const Cell c = cornerCk * ChunkSide + Cell{x, 1, z};
            setVoxel(game.world, c, Material::Granite);
            setCover(game.world.cover, c, {Material::Sand, 4, 0, Material::Air, 0, 120});
        }
    }
    setCover(game.world.cover, pCell, {Material::Snow, 5, 0, Material::Soil, 2, 0});
    for (int s = 0; s < 25; ++s) {
        stepCoverMoistureAndPhase(game, game.physics.feet(), 24.0, {1.0, 0.0, 0.0}, 0.9, 0.25);
    }
    expect(coverAt(game.world.cover, pCell).steps < 5,
           "Multi-chunk populated corner never starves moisture/thawing updates in playerChunk");

    // 5. Exact per-constituent (Snow & Soil) conservation on 80 kg footprint across center + rims + grains.
    for (int dz = -1; dz <= 1; ++dz) {
        for (int dx = -1; dx <= 1; ++dx) {
            const Cell c = pCell + Cell{dx, 0, dz};
            if (chunkOf(c) != ck) loadChunk(game.world, ChunkVoxels{chunkOf(c), {}, 0, 0});
            if (chunkOf(c + Cell{0, 1, 0}) != ck) loadChunk(game.world, ChunkVoxels{chunkOf(c + Cell{0, 1, 0}), {}, 0, 0});
            setVoxel(game.world, c, Material::Granite);
            setVoxel(game.world, c + Cell{0, 1, 0}, Material::Air);
            setCover(game.world.cover, c, {});
        }
    }
    game.sand.grains.clear();
    setCover(game.world.cover, pCell, {Material::Snow, 8, 0, Material::Soil, 3, 96});
    Position feetPos = cellCenter(pCell);
    feetPos[1] += VoxelSize * 0.5 + 8.0 * CoverStepHeight;
    game.looseCover.stepDistance = 1.0;
    disturbLooseCoverByPlayer(game, feetPos, {2.5, 0.0, 0.0}, {0.0, 0.0, 0.0}, true, false, 0.0, 9.81, 0.02, 12.0);
    int snowTotal = 0, soilTotal = 0;
    const auto tally = [&](SurfaceCover sc) {
        if (sc.steps == 0) return;
        const int pri = coverPrimarySteps(sc);
        if (sc.material == Material::Snow) snowTotal += pri;
        if (sc.material == Material::Soil) soilTotal += pri;
        if (sc.secondary == Material::Snow) snowTotal += int(sc.secondarySteps);
        if (sc.secondary == Material::Soil) soilTotal += int(sc.secondarySteps);
    };
    tally(coverAt(game.world.cover, pCell));
    for (Cell side : std::array<Cell, 4>{{{1, 0, 0}, {-1, 0, 0}, {0, 0, 1}, {0, 0, -1}}}) {
        tally(coverAt(game.world.cover, pCell + side));
    }
    for (const SandGrain& g : game.sand.grains) {
        tally({g.material, g.sixteenths, g.thermal, g.secondary, g.secondarySteps, g.moisture});
    }
    expect(snowTotal == 5 && soilTotal == 3,
           "80 kg footprint on mixed Snow+Soil strictly conserves both Snow (5) and Soil (3) across center, rims & grains");

    // 6. Reanchor stash + restore preserves mixture constituents and pore moisture.
    setCover(game.world.cover, pCell, {Material::Snow, 7, 0, Material::Soil, 3, 180});
    const Cell pCol{ck.x, 0, ck.z};
    game.world.streamed->sky[pCol] = ck.y + 1;
    game.stream.columns[pCol] = StreamColumn{.resolved = true, .low = ck.y, .high = ck.y, .levels = {ck.y}};
    const auto anchor = game.anchor;
    reanchorTerrainCover(game, anchor);
    game.stream.loaded.push_back({ck, 0x3f, true, false, {}});
    restoreTerrainCover(game);
    const SurfaceCover restored = coverAt(game.world.cover, pCell);
    expect(restored.steps == 7 && restored.material == Material::Snow
               && restored.secondary == Material::Soil && restored.secondarySteps == 3 && restored.moisture == 180,
           "Reanchor stash/restore preserves mixed cover secondary constituent and pore moisture");
}

void voxelWaveOpticsRevisionAndConservation() {
    // 1. Foam & turbidity decoupled from greedy top-face geometry into 160x160 RGBA8 opticsRgba.
    VoxelWaveState st{};
    st.initialized = true;
    st.hasWater = true;
    st.meshRevision = 7;
    st.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    for (int j = 10; j < 20; ++j) {
        for (int i = 10; i < 20; ++i) {
            auto& c = st.cells[size_t(j) * size_t(VoxelWaveGridSide) + size_t(i)];
            c.bedY = 0.0f;
            c.h = 1.0f;
            c.foam = (i < 15) ? 0.0f : 0.95f;
            c.sediment = (j < 15) ? 0.0f : 1.0f;
            c.flags = 1u | 2u | 4u;
        }
    }
    const auto mesh = meshVoxelWaveField(st);
    expect(mesh.has_value() && mesh->revision == 7 && mesh->buckets.size() == 1,
           "VoxelWaveMesh carries exact revision and merges uniform-height cells into one bucket");
    int topFaceCount = 0;
    const auto& faces = mesh->buckets[0].faces;
    for (size_t k = 0; k < faces.size(); k += FaceWords) {
        if (faces[k] == 1 && faces[k + 1] == 1) ++topFaceCount;
    }
    expect(topFaceCount == 1,
           "Varying foam & sediment across a flat water patch never fragments greedy +Y top geometry");
    expect(mesh->opticsRgba.size() == size_t(VoxelWaveGridSide * VoxelWaveGridSide * 4),
           "VoxelWaveMesh packs a full 160x160 RGBA8 optics map");
    const size_t calmIdx = (size_t(12) * size_t(VoxelWaveGridSide) + size_t(12)) * 4;
    const size_t foamyIdx = (size_t(17) * size_t(VoxelWaveGridSide) + size_t(17)) * 4;
    const size_t dryOptIdx = (size_t(2) * size_t(VoxelWaveGridSide) + size_t(2)) * 4;
    expect(mesh->opticsRgba[calmIdx + 0] == 0 && mesh->opticsRgba[foamyIdx + 0] > 230
               && mesh->opticsRgba[calmIdx + 1] == 0 && mesh->opticsRgba[foamyIdx + 1] > 180
               && mesh->opticsRgba[dryOptIdx + 2] == 128 && mesh->opticsRgba[dryOptIdx + 3] == 128,
           "160x160 opticsRgba encodes per-cell foam (R), sediment turbidity (G), and neutral (128,128) slope on dry cells");

    // 1b. Physical SWE surface slope (dEta/dx, dEta/dz) packing into B/A channels & outer-ring hole-cutout meshing.
    VoxelWaveState outerSt = makeOuterVoxelWaveState();
    outerSt.initialized = true;
    outerSt.hasWater = true;
    outerSt.originX = -VoxelWaveGridSide / 2;
    outerSt.originZ = -VoxelWaveGridSide / 2;
    outerSt.meshRevision = 3;
    outerSt.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    for (int j = 0; j < VoxelWaveGridSide; ++j) {
        for (int i = 0; i < VoxelWaveGridSide; ++i) {
            auto& c = outerSt.cells[size_t(j) * size_t(VoxelWaveGridSide) + size_t(i)];
            c.bedY = -2.0f;
            c.h = 2.0f + 0.15f * float(i); // positive dEta/dx slope = 0.15 / 1.25 = +0.12
            c.flags = 1u | 2u | 4u | 8u;
        }
    }
    const std::array<double, 4> innerHole{-20.0, 20.0, -20.0, 20.0};
    const auto outerMesh = meshVoxelWaveField(outerSt, &innerHole);
    expect(outerMesh.has_value() && !outerMesh->empty(),
           "Outer 200x200 m SWE ring meshes cleanly around a 40x40 m inner hole cutout");
    const size_t slopeCell = (size_t(20) * size_t(VoxelWaveGridSide) + size_t(20)) * 4;
    expect(outerMesh->opticsRgba[slopeCell + 2] > 135 && std::abs(int(outerMesh->opticsRgba[slopeCell + 3]) - 128) <= 2,
           "SWE opticsRgba encodes physical positive dEta/dx surface slope in B and flat dEta/dz in A");
    bool faceInsideHole = false;
    int topFacesChecked = 0;
    const double oxWorld = double(outerMesh->homeCells.x) * outerMesh->cellEdge;
    const double ozWorld = double(outerMesh->homeCells.z) * outerMesh->cellEdge;
    for (const auto& b : outerMesh->buckets) {
        for (size_t k = 0; k < b.faces.size(); k += FaceWords) {
            const bool isTop = (b.faces[k] == 1 && b.faces[k + 1] == 1);
            if (!isTop) continue;
            ++topFacesChecked;
            // For axis=1 (+Y), FaceMesh layout is [axis, sign, voxelY, lowU(j/Z), lowV(i/X), sizeU(d/Z), sizeV(w/X), mat, cov].
            const double fx = double(b.faces[k + 4]) * outerMesh->cellEdge + oxWorld;
            const double fz = double(b.faces[k + 3]) * outerMesh->cellEdge + ozWorld;
            const double fw = double(b.faces[k + 6]) * outerMesh->cellEdge;
            const double fh = double(b.faces[k + 5]) * outerMesh->cellEdge;
            if (fx < innerHole[1] - 0.01 && (fx + fw) > innerHole[0] + 0.01 &&
                fz < innerHole[3] - 0.01 && (fz + fh) > innerHole[2] + 0.01) {
                faceInsideHole = true;
            }
        }
    }
    expect(topFacesChecked > 0 && !faceInsideHole,
           "Outer SWE ring suppresses all top faces overlapping the exact inner 40x40 m hole bounds");

    // 1c. Nested outer (15 Hz) -> inner (30 Hz) open-water wave forcing coupling.
    Game nestedGame;
    const auto& nPlanet = nestedGame.nature.sphere.planet;
    geometry::Vec3 offshore{};
    for (const geometry::Vec3 u : nPlanet.grid->centre) {
        const auto cand = terrain::sampleTerrain(planet::planetTerrainContext(nPlanet), u);
        if (cand.oceanConnected && cand.ground < nPlanet.ocean.seaLevel - 100.0) {
            offshore = u;
            break;
        }
    }
    expect(geometry::length(offshore) > 0.0, "Nested SWE coupling test requires an open-ocean column");
    Command toSea{};
    toSea.teleportSphere = offshore;
    advance(nestedGame, toSea);
    const Position nFeet = nestedGame.physics.feet();
    const float seaY = float(nPlanet.ocean.seaLevel + nestedGame.waves.tideHeight);
    nestedGame.outerVoxelWaves = makeOuterVoxelWaveState();
    nestedGame.outerVoxelWaves.initialized = true;
    nestedGame.outerVoxelWaves.hasWater = true;
    nestedGame.outerVoxelWaves.originX = int(std::floor(nFeet[0] / OuterVoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    nestedGame.outerVoxelWaves.originZ = int(std::floor(nFeet[2] / OuterVoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    nestedGame.outerVoxelWaves.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    nestedGame.outerVoxelWaves.scratch = nestedGame.outerVoxelWaves.cells;
    for (auto& c : nestedGame.outerVoxelWaves.cells) {
        c.bedY = seaY - 2.0f;
        c.h = 3.2f; // +1.2 m physical surge in outer ring above mean sea level
        c.flags = 1u | 2u | 4u | 8u;
    }
    nestedGame.voxelWaves = VoxelWaveState{};
    nestedGame.voxelWaves.initialized = true;
    nestedGame.voxelWaves.hasWater = true;
    nestedGame.voxelWaves.originX = int(std::floor(nFeet[0] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    nestedGame.voxelWaves.originZ = int(std::floor(nFeet[2] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    nestedGame.voxelWaves.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    nestedGame.voxelWaves.scratch = nestedGame.voxelWaves.cells;
    for (auto& c : nestedGame.voxelWaves.cells) {
        c.bedY = seaY - 2.0f;
        c.h = 2.0f; // calm sea level
        c.flags = 1u | 2u | 4u | 8u;
    }
    const uint64_t outerRev0 = nestedGame.outerVoxelWaves.meshRevision;
    for (int s = 0; s < 4; ++s) {
        stepVoxelWaveField(nestedGame, 1.0 / 30.0, double(s) / 30.0);
    }
    const float borderEta = nestedGame.voxelWaves.cells[size_t(1) * size_t(VoxelWaveGridSide) + size_t(80)].bedY
                          + nestedGame.voxelWaves.cells[size_t(1) * size_t(VoxelWaveGridSide) + size_t(80)].h;
    expect(nestedGame.outerVoxelWaves.meshRevision > outerRev0 && borderEta > seaY + 0.5f,
           "Outer 15 Hz SWE ring advances and couples open-water surge height into the inner 30 Hz sponge border");

    // 2. Mesh revision caching: sub-30 Hz frames and paused frames skip redundant remeshing.
    Game game;
    game.voxelWaves = st;
    game.voxelWaves.scratch = st.cells;
    game.voxelWaves.originX = int(std::floor(game.physics.feet()[0] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    game.voxelWaves.originZ = int(std::floor(game.physics.feet()[2] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    game.lastMeshedWaveRevision = 0;
    Command paused{};
    paused.active = false;
    const Frame f1 = advance(game, paused);
    const Frame f2 = advance(game, paused);
    expect(f1.voxelWaveMesh.has_value() && !f2.voxelWaveMesh.has_value() && f2.voxelWaveActive,
           "Game::advance emits voxelWaveMesh once per revision and skips remeshing when unchanged/paused");

    // 3. Snow erosion melts into liquid water (no snow->sand alchemy) & VolcanicAsh conserves identity + 1/4 area.
    const Position feet = game.physics.feet();
    const int ox = int(std::floor(feet[0] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    const int oz = int(std::floor(feet[2] / VoxelWaveCellEdge)) - VoxelWaveGridSide / 2;
    game.voxelWaves = VoxelWaveState{};
    game.voxelWaves.initialized = true;
    game.voxelWaves.hasWater = true;
    game.voxelWaves.originX = ox;
    game.voxelWaves.originZ = oz;
    game.voxelWaves.cells.assign(size_t(VoxelWaveGridSide * VoxelWaveGridSide), VoxelWaveCell{});
    game.voxelWaves.scratch = game.voxelWaves.cells;
    // Set up interior snow-covered bed with fast flow so Shields erosion triggers deterministically.
    const int baseY = int(std::floor(feet[1] / double(VoxelSize)));
    for (int j = 4; j < VoxelWaveGridSide - 4; ++j) {
        const double wz = (double(oz + j) + 0.5) * VoxelWaveCellEdge;
        for (int i = 4; i < VoxelWaveGridSide - 4; ++i) {
            const double wx = (double(ox + i) + 0.5) * VoxelWaveCellEdge;
            auto& c = game.voxelWaves.cells[size_t(j) * size_t(VoxelWaveGridSide) + size_t(i)];
            c.bedY = float(double(baseY + 1) * double(VoxelSize) + 4.0 * CoverStepHeight);
            c.h = 0.45f;
            c.hu = c.h * 2.5f; // well above Snow (0.55 m/s) & VolcanicAsh (0.55 m/s) Shields thresholds
            c.hv = 0.0f;
            c.flags = 1u;
            const Cell bedCell = cellAt({wx, double(c.bedY) - 0.04, wz});
            const Cell ck = chunkOf(bedCell);
            if (!known(game.world, ck)) loadChunk(game.world, ChunkVoxels{ck, {}, 0, 0});
            const Cell aboveCk = chunkOf(bedCell + Cell{0, 1, 0});
            if (!known(game.world, aboveCk)) loadChunk(game.world, ChunkVoxels{aboveCk, {}, 0, 0});
            setVoxel(game.world, bedCell, Material::Granite);
            setVoxel(game.world, bedCell + Cell{0, 1, 0}, Material::Air);
            setCover(game.world.cover, bedCell, {i < VoxelWaveGridSide / 2 ? Material::Snow : Material::VolcanicAsh, 4});
        }
    }
    stepVoxelWaveField(game, 1.0 / 30.0, 0.0);
    bool sawAshSediment = false;
    bool sawAlchemicalSand = false;
    for (const auto& c : game.voxelWaves.cells) {
        if (c.sediment > 0.0f) {
            if (c.sedimentMat == Material::VolcanicAsh) sawAshSediment = true;
            if (c.sedimentMat == Material::Sand) sawAlchemicalSand = true;
        }
    }
    expect(sawAshSediment && !sawAlchemicalSand,
           "Shields erosion preserves VolcanicAsh material identity and melts Snow without conjuring Sand");
}

} // namespace

void testCover() {
    coverFacesFollowSurface();
    coverPromotesAndSurvivesStreaming();
    promotionKeepsAliasedOrigin();
    thermalCoverAndViscousLava();
    lightSixteenthGrainSettling();
    voxelWavePropagationAndMeshing();
    coverMoistureAndMixingPhysics();
    voxelWaveOpticsRevisionAndConservation();
}
