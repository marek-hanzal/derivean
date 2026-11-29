#include "voxel/type/CellCache.hpp"
#include "water/type/Water.hpp"
#include "water/type/WaterTransfer.hpp"

namespace derivean {
namespace {

void face(FaceMesh& result, int axis, int sign, int plane, int u, int v, int width, int height) {
    result.insert(result.end(), {int16_t(axis), int16_t(sign), int16_t(plane), int16_t(u), int16_t(v),
                                 int16_t(width), int16_t(height), int16_t(Material::Water), 0});
}

int localWaterAt(CellCache<const WaterBrick>& cache, const WaterState& state, Cell point) {
    const Cell tile = tileOf(point);
    const WaterBrick* brick = cachedFindConst(cache, state.bricks, tile);
    if (!brick) return 0;
    const Cell local = point - tile * VoxelsPerMeter;
    const int idx = (local.y * VoxelsPerMeter + local.z) * VoxelsPerMeter + local.x;
    return int(brick->amount[size_t(idx)]);
}

Material localMaterialAt(CellCache<const TerrainChunk>& cache, const VoxelWorld& world, Cell point) {
    const Cell key = chunkOf(point);
    const TerrainChunk* chunk = cachedFindConst(cache, world.chunks, key);
    if (!chunk) return known(world, key) ? Material::Air : Unloaded;
    const Cell local = point - key * ChunkSide;
    const int tx = local.x / VoxelsPerMeter, ty = local.y / VoxelsPerMeter, tz = local.z / VoxelsPerMeter;
    const int ox = local.x - tx * VoxelsPerMeter, oy = local.y - ty * VoxelsPerMeter, oz = local.z - tz * VoxelsPerMeter;
    constexpr int kTileSide = TerrainChunk::TileSide;
    const size_t tileIdx = size_t((ty * kTileSide + tz) * kTileSide + tx);
    const size_t offset = size_t((oy * VoxelsPerMeter + oz) * VoxelsPerMeter + ox);
    const TerrainTile& tile = chunk->tiles[tileIdx];
    return tile.detail ? (*tile.detail)[offset] : tile.uniform;
}

} // namespace

// Sparse brick-driven water mesher: iterates only wet bricks inside `chunk` using stack-local cell caches
// (100% thread-safe for parallel chunk meshing without mutating `state.found` or `world.found`; DREV-022).
FaceMesh meshWater(const WaterState& state, const VoxelWorld& world, Cell chunk) {
    FaceMesh result;
    if (!state.chunks.contains(chunk)) return result;
    CellCache<const WaterBrick> brickCache;
    CellCache<const TerrainChunk> chunkCache;
    const Bounds area = chunkBounds(chunk);
    const Cell first = tileOf(area.min);
    const Cell last = tileOf(area.max - Cell{1, 1, 1});
    const Cell up{0, 1, 0}, down{0, -1, 0};
    for (int ty = first.y; ty <= last.y; ++ty)
        for (int tz = first.z; tz <= last.z; ++tz)
            for (int tx = first.x; tx <= last.x; ++tx) {
                const Cell tile{tx, ty, tz};
                const WaterBrick* brick = cachedFindConst(brickCache, state.bricks, tile);
                if (!brick || !brick->wet) continue;
                const Cell tileOrigin = tile * VoxelsPerMeter;
                for (int i = 0; i < TerrainTile::CellCount; ++i) {
                    const int amount = int(brick->amount[size_t(i)]);
                    if (amount == 0) continue;
                    const Cell point = tileOrigin + Cell{
                        i % VoxelsPerMeter,
                        i / (VoxelsPerMeter * VoxelsPerMeter),
                        (i / VoxelsPerMeter) % VoxelsPerMeter,
                    };
                    const Cell local = (point - area.min) * WaterUnits;
                    if (amount < WaterUnits
                        || (localWaterAt(brickCache, state, point + up) == 0
                            && localMaterialAt(chunkCache, world, point + up) == Material::Air))
                        face(result, 1, 1, local.y + amount, local.z, local.x, WaterUnits, WaterUnits);
                    if (localWaterAt(brickCache, state, point + down) < WaterUnits
                        && localMaterialAt(chunkCache, world, point + down) == Material::Air)
                        face(result, 1, -1, local.y, local.z, local.x, WaterUnits, WaterUnits);
                    for (Cell offset : Neighbors) {
                        if (offset.y) continue;
                        const Cell adjacent = point + offset;
                        if (localMaterialAt(chunkCache, world, adjacent) != Material::Air) continue;
                        const int exposedAbove = localWaterAt(brickCache, state, adjacent);
                        if (exposedAbove >= amount) continue;
                        const int axis = offset.x ? 0 : 2;
                        const int sign = offset[axis];
                        const int plane = local[axis] + (sign > 0 ? WaterUnits : 0);
                        if (axis == 0)
                            face(result, axis, sign, plane, local.y + exposedAbove, local.z,
                                 amount - exposedAbove, WaterUnits);
                        else
                            face(result, axis, sign, plane, local.x, local.y + exposedAbove,
                                 WaterUnits, amount - exposedAbove);
                    }
                }
            }
    return result;
}

} // namespace derivean
