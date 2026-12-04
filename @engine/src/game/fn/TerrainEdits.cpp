#include "planet/fn/SurfaceContext.hpp"
#include "game/type/TerrainEdits.hpp"
#include "terrain/fn/Terrain.hpp"
#include "game/type/WorldProjection.hpp"
#include "granular/fn/Slope.hpp"

namespace derivean {
namespace {

void spawnDebris(Game& game, Frame& frame, const VoxelPiece& piece, bool emitImpact,
                 std::optional<Pose> explicitPose = std::nullopt,
                 Position linearVel = {}, Position angularVel = {}) {
    const Bounds bounds = piece.voxels.bounds;
    Voxels halo(bounds.padded(1));
    Material dominant = Material::Basalt;
    for (int y = bounds.min.y; y < bounds.max.y; ++y)
        for (int z = bounds.min.z; z < bounds.max.z; ++z)
            for (int x = bounds.min.x; x < bounds.max.x; ++x) {
                const Material m = piece.voxels[{x, y, z}];
                halo[{x, y, z}] = m;
                if (m != Material::Air) dominant = m;
            }
    const auto body = explicitPose
        ? game.physics.addDebris(piece, *explicitPose, linearVel, angularVel)
        : game.physics.addDebris(piece);
    const auto [initLo, initHi] = game.physics.extent(body);
    const Pose initPose = game.physics.pose(body);
    game.bodies.push_back({body, piece.mass, false, piece, initPose, initLo, initHi,
                           game.physics.localCenterOfMass(body)});
    frame.spawned.push_back({body.GetIndexAndSequenceNumber(), meshFaces(halo, bounds)});
    if (emitImpact) {
        const Position pos{
            (bounds.min.x + bounds.max.x) * 0.5 * double(VoxelSize),
            (bounds.min.y + bounds.max.y) * 0.5 * double(VoxelSize),
            (bounds.min.z + bounds.max.z) * 0.5 * double(VoxelSize),
        };
        const float energy = static_cast<float>(std::clamp(std::log1p(piece.mass * 0.01) / 5.0, 0.25, 1.0));
        frame.impacts.push_back({pos, dominant, energy, ImpactKind::Collapse});
    }
}

void publishCollapse(Game& game, Frame& frame, std::vector<Cell>& changed, CollapseResult result, size_t first) {
    for (;;) {
        for (const auto& [cell, material] : result.loose) scatterSand(game.sand, std::span<const Cell>(&cell, 1), material);
        for (const auto& piece : result.pieces) spawnDebris(game, frame, piece, true);
        const size_t next = changed.size();
        releaseSandNear(game.sand, game.world, changed, first);
        if (changed.size() == next) break;
        first = changed.size();
        result = collapse(game.world, changed, &game.supportQueue, next);
    }
    markTerrainChanged(game, changed);
}

// Physical brittle-ductile digging limit: rock deeper than `digFloor` below local ground cannot be dug.
bool belowDigFloor(const Game& game, Cell point) {
    const double lx = (point.x + 0.5) * double(VoxelSize);
    const double ly = (point.y + 0.5) * double(VoxelSize);
    const double lz = (point.z + 0.5) * double(VoxelSize);
    const geometry::Vec3 u = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * lx + game.anchor.south * lz);
    const terrain::TerrainColumn col = terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), u);
    return (col.ground - ly) >= col.digFloor;
}

void dig(Game& game, Frame& frame, Cell center, int radius, BrushShape shape) {
    // Fast check at center: only invoke per-voxel digFloor guard when brush reaches near the brittle-ductile floor.
    const double cx = (center.x + 0.5) * double(VoxelSize);
    const double cy = (center.y + 0.5) * double(VoxelSize);
    const double cz = (center.z + 0.5) * double(VoxelSize);
    const geometry::Vec3 cu = geometry::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * cx + game.anchor.south * cz);
    const terrain::TerrainColumn ccol = terrain::sampleTerrain(planet::planetTerrainContext(game.nature.sphere.planet), cu);
    const double margin = double(radius) * double(VoxelSize) + 16.0;
    const bool nearFloor = (ccol.ground - cy) + margin >= ccol.digFloor;
    const SurfaceCover centerCover = coverAt(game.world.cover, center);
    const Material dugMat = centerCover.steps ? centerCover.material : materialAt(game.world, center);
    auto changed = nearFloor
        ? carve(game.world, center, radius, shape, &game.excavatedKg, [&](Cell p) { return !belowDigFloor(game, p); })
        : carve(game.world, center, radius, shape, &game.excavatedKg);
    if (changed.empty() && centerCover.steps > 0) {
        // Peel 1/16 SurfaceCover off bedrock or belowDigFloor where the substrate itself cannot be dug.
        game.excavatedKg += coverEffectiveDensity(centerCover) * double(VoxelVolume) * centerCover.steps / CoverSteps;
        setCover(game.world.cover, center, {});
        game.coverProjection.projected.erase(center);
        const Cell ck = chunkOf(center);
        game.dirtyColliders.insert(ck);
        if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) game.view.queue.push_back(ck);
        const Cell local = center - ck * ChunkSide;
        for (const Cell d : std::array<Cell, 4>{{{-1, 0, 0}, {1, 0, 0}, {0, 0, -1}, {0, 0, 1}}}) {
            if ((d.x < 0 && local.x == 0) || (d.x > 0 && local.x == ChunkSide - 1) ||
                (d.z < 0 && local.z == 0) || (d.z > 0 && local.z == ChunkSide - 1)) {
                const Cell nb = ck + d;
                if (!game.dirtyTerrain.contains(nb) && game.world.chunks.contains(nb)) game.view.queue.push_back(nb);
            }
        }
        frame.impacts.push_back({{cx, cy, cz}, centerCover.material, 0.35f, ImpactKind::Dig});
        return;
    }
    if (changed.empty()) return;
    frame.impacts.push_back({
        {cx, cy, cz},
        dugMat != Material::Air ? dugMat : ccol.surface,
        static_cast<float>(std::clamp(0.32 + 0.08 * std::log1p(double(changed.size())), 0.30, 1.0)),
        ImpactKind::Dig,
    });
    releaseSand(game.sand, game.world, changed);
    resolveTerrainRemovals(game, frame, changed, 0);
}

void place(Game& game, Frame& frame, Cell point) {
    if (!game.buildStock || materialAt(game.world, point) != Material::Air ||
        game.physics.overlapsMovingVoxel(point) || !displaceWater(game.water, game.world, point)) return;
    // Conserve any 1/16 SurfaceCover sitting on `point - Up` by launching it aside before placement.
    const Cell support = point - Cell{0, 1, 0};
    if (const SurfaceCover prev = coverAt(game.world.cover, support); prev.steps > 0) {
        launchSandGrain(game.sand, cellCenter(point + Cell{0, 1, 0}), {0.6, 1.1, 0.4},
                        prev.material, prev.steps, prev.moisture, prev.secondary, prev.secondarySteps, prev.thermal);
        game.coverProjection.projected.erase(support);
    }
    setVoxel(game.world, point, Material::Basalt);
    --game.buildStock;
    markTerrainChanged(game, std::span<const Cell>(&point, 1));
    frame.impacts.push_back({
        {(point.x + 0.5) * double(VoxelSize), (point.y + 0.5) * double(VoxelSize), (point.z + 0.5) * double(VoxelSize)},
        Material::Basalt,
        0.55f,
        ImpactKind::Place,
    });
}

} // namespace

void resolveTerrainRemovals(Game& game, Frame& frame, std::vector<Cell>& changed, size_t firstRemoval) {
    const size_t firstCollapse = changed.size();
    auto detached = collapse(game.world, changed, &game.supportQueue, firstRemoval);
    publishCollapse(game, frame, changed, std::move(detached), firstCollapse);
}

void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece) {
    // Re-anchoring existing resting debris across a floating-origin recenter is not a new collapse impact.
    spawnDebris(game, frame, piece, false);
}

void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece,
                      Pose pose, Position linearVel, Position angularVel) {
    spawnDebris(game, frame, piece, false, pose, linearVel, angularVel);
}

void retryTerrainSupport(Game& game, Frame& frame) {
    if (game.supportQueue.waiting.empty()) return;
    std::vector<Cell> changed;
    auto detached = retryCollapse(game.world, changed, game.supportQueue);
    publishCollapse(game, frame, changed, std::move(detached), 0);
}

bool triggerSeismicRockfall(Game& game, Frame& frame, double pgaG) {
    if (!std::isfinite(pgaG) || pgaG < 0.06) return false;
    const Position eye = game.physics.eye();
    const double altAgl = frame.ground ? std::max(0.0, eye[1] - *frame.ground) : 0.0;
    if (altAgl > 60.0) return false;
    if (game.clock - game.seismicRockfallClock < 2.5) return false;
    game.seismicRockfallClock = game.clock;

    const Cell center = cellAt(eye);
    std::vector<Cell> changed;
    constexpr int Step = 4; // 0.5 m stride across local loaded cliffs/overhangs
    for (int dy = -8; dy <= 56 && changed.size() < 4; dy += Step) {
        for (int dz = -48; dz <= 48 && changed.size() < 4; dz += Step) {
            for (int dx = -48; dx <= 48 && changed.size() < 4; dx += Step) {
                const Cell c{center.x + dx, center.y + dy, center.z + dz};
                if (!known(game.world, chunkOf(c))) continue;
                const Material m = materialAt(game.world, c);
                const MaterialInfo info = materialInfo(m);
                if (m == Material::Bedrock || info.matter == Matter::Gas || info.matter == Matter::Liquid) continue;
                const Cell below{c.x, c.y - 1, c.z};
                if (!known(game.world, chunkOf(below)) || materialAt(game.world, below) != Material::Air) continue;
                const bool loose = (info.matter == Matter::Granular || m == Material::Leaf);
                if (!loose && pgaG < 0.14) continue;
                if (belowDigFloor(game, c)) continue;
                setVoxel(game.world, c, Material::Air);
                changed.push_back(c);
                if (loose) {
                    scatterSand(game.sand, std::span<const Cell>(&c, 1), m);
                } else {
                    const float mass = float(info.density * double(VoxelSize) * double(VoxelSize) * double(VoxelSize));
                    VoxelPiece piece{Voxels(Bounds{c, c + Cell{1, 1, 1}}), mass, info.friction};
                    piece.voxels[c] = m;
                    spawnDebris(game, frame, piece, true);
                }
            }
        }
    }
    if (!changed.empty()) {
        releaseSand(game.sand, game.world, changed);
        resolveTerrainRemovals(game, frame, changed, 0);
    }
    // Emit a low-frequency ground-motion rumble impact attenuated with altitude AGL.
    const double altDamp = std::exp(-altAgl / 45.0);
    const float energy = static_cast<float>(std::clamp(std::sqrt(pgaG / 0.35) * altDamp, 0.15, 1.0));
    frame.impacts.push_back({{eye[0], eye[1] - 1.5, eye[2]}, Material::Basalt, energy, ImpactKind::Collapse});
    return !changed.empty();
}

void advanceTerrainGrains(Game& game, Frame& frame, double dt, double lowestMoving) {
    const Position wind{game.windX, 0.0, game.windZ};
    const size_t firstRemoval = stepSand(game.sand, game.world, game.water, dt, game.landed, &game.physics, lowestMoving, wind);
    if (firstRemoval < game.landed.size()) resolveTerrainRemovals(game, frame, game.landed, firstRemoval);
    else markTerrainChanged(game, game.landed);
    game.landed.clear();
    if (!game.sand.dirtyCoverChunks.empty()) {
        for (const Cell ck : game.sand.dirtyCoverChunks) {
            if (!game.dirtyTerrain.contains(ck) && game.world.chunks.contains(ck)) {
                game.view.queue.push_back(ck);
            }
        }
        game.sand.dirtyCoverChunks.clear();
    }
}

void editTerrain(Game& game, Frame& frame, const RayHit& hit, const Command& command) {
    if (!hit.terrain) return;
    if (command.dig) {
        const int r = std::clamp(command.radius, 1, MaxBrushRadius);
        dig(game, frame, hit.voxel, r, command.shape);
        wakeLavaAround(game, hit.voxel, r + 2);
    } else if (command.place && hit.face != Cell{}) {
        place(game, frame, hit.voxel + hit.face);
        wakeLavaAround(game, hit.voxel + hit.face, 2);
    }
}

} // namespace derivean
