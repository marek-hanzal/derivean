#include "game/type/TerrainEdits.hpp"
#include "game/type/WorldProjection.hpp"

namespace derivean {
namespace {

void spawnDebris(Game& game, Frame& frame, const VoxelPiece& piece,
                 std::optional<Pose> explicitPose = std::nullopt,
                 Position linearVel = {}, Position angularVel = {}) {
    const Bounds bounds = piece.voxels.bounds;
    Voxels halo(bounds.padded(1));
    for (int y = bounds.min.y; y < bounds.max.y; ++y)
        for (int z = bounds.min.z; z < bounds.max.z; ++z)
            for (int x = bounds.min.x; x < bounds.max.x; ++x)
                halo[{x, y, z}] = piece.voxels[{x, y, z}];
    const auto body = explicitPose
        ? game.physics.addDebris(piece, *explicitPose, linearVel, angularVel)
        : game.physics.addDebris(piece);
    const double initialBottom = game.physics.verticalExtent(body).first;
    game.bodies.push_back({body, piece.mass, false, initialBottom, true, piece});
    frame.spawned.push_back({body.GetIndexAndSequenceNumber(), meshFaces(halo, bounds)});
}

// Physical brittle-ductile digging limit: rock deeper than `digFloor` below local ground cannot be dug.
bool belowDigFloor(const Game& game, Cell point) {
    const double lx = (point.x + 0.5) * double(VoxelSize);
    const double ly = (point.y + 0.5) * double(VoxelSize);
    const double lz = (point.z + 0.5) * double(VoxelSize);
    const sim::Vec3 u = sim::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * lx + game.anchor.south * lz);
    const sim::SphereTerrainColumn col = sim::sampleSphereTerrain(game.nature.sphere.planet, u);
    return (col.ground - ly) >= col.digFloor;
}

void dig(Game& game, Frame& frame, Cell center, int radius, BrushShape shape) {
    // Fast check at center: only invoke per-voxel digFloor guard when brush reaches near the brittle-ductile floor.
    const double cx = (center.x + 0.5) * double(VoxelSize);
    const double cy = (center.y + 0.5) * double(VoxelSize);
    const double cz = (center.z + 0.5) * double(VoxelSize);
    const sim::Vec3 cu = sim::normalized(game.anchor.up * game.anchor.radius + game.anchor.east * cx + game.anchor.south * cz);
    const sim::SphereTerrainColumn ccol = sim::sampleSphereTerrain(game.nature.sphere.planet, cu);
    const double margin = double(radius) * double(VoxelSize) + 16.0;
    const bool nearFloor = (ccol.ground - cy) + margin >= ccol.digFloor;
    auto changed = nearFloor
        ? carve(game.world, center, radius, shape, &game.excavatedKg, [&](Cell p) { return !belowDigFloor(game, p); })
        : carve(game.world, center, radius, shape, &game.excavatedKg);
    if (changed.empty()) return;
    releaseSand(game.sand, game.world, changed);
    auto detached = collapse(game.world, changed);
    for (const auto& [cell, material] : detached.loose) scatterSand(game.sand, std::span<const Cell>(&cell, 1), material);
    markTerrainChanged(game, changed);
    for (const auto& piece : detached.pieces) spawnDebris(game, frame, piece);
}

void place(Game& game, Cell point) {
    if (!game.buildStock || materialAt(game.world, point) != Material::Air ||
        game.physics.overlapsMovingVoxel(point) || !displaceWater(game.water, game.world, point)) return;
    setVoxel(game.world, point, Material::Basalt);
    --game.buildStock;
    markTerrainChanged(game, std::span<const Cell>(&point, 1));
}

} // namespace

void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece) {
    spawnDebris(game, frame, piece);
}

void spawnDebrisPiece(Game& game, Frame& frame, const VoxelPiece& piece,
                      Pose pose, Position linearVel, Position angularVel) {
    spawnDebris(game, frame, piece, pose, linearVel, angularVel);
}

void editTerrain(Game& game, Frame& frame, const RayHit& hit, const Command& command) {
    if (!hit.terrain) return;
    if (command.dig) dig(game, frame, hit.voxel, std::clamp(command.radius, 1, MaxBrushRadius), command.shape);
    else if (command.place && hit.face != Cell{}) place(game, hit.voxel + hit.face);
}

} // namespace derivean
