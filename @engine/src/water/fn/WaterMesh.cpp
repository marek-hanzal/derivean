#include "water/type/Water.hpp"
#include "water/type/WaterTransfer.hpp"

namespace derivean {
namespace {

void face(FaceMesh& result, int axis, int sign, int plane, int u, int v, int width, int height) {
    result.insert(result.end(), {int16_t(axis), int16_t(sign), int16_t(plane), int16_t(u), int16_t(v),
                                 int16_t(width), int16_t(height), int16_t(Material::Water), 0});
}

} // namespace

// Sparse brick-driven water mesher: iterates only wet bricks inside `chunk` and queries `materialAt` directly,
// eliminating the dense 34³ `sampleWorld` halo copy and 32³ full-chunk scan on every coastal tick (DREV-022).
FaceMesh meshWater(const WaterState& state, const VoxelWorld& world, Cell chunk) {
    FaceMesh result;
    if (!state.chunks.contains(chunk)) return result;
    const Bounds area = chunkBounds(chunk);
    const Cell first = tileOf(area.min);
    const Cell last = tileOf(area.max - Cell{1, 1, 1});
    const Cell up{0, 1, 0}, down{0, -1, 0};
    for (int ty = first.y; ty <= last.y; ++ty)
        for (int tz = first.z; tz <= last.z; ++tz)
            for (int tx = first.x; tx <= last.x; ++tx) {
                const Cell tile{tx, ty, tz};
                const WaterBrick* brick = brickAt(state, tile);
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
                    if (amount < WaterUnits || (waterAt(state, point + up) == 0 && materialAt(world, point + up) == Material::Air))
                        face(result, 1, 1, local.y + amount, local.z, local.x, WaterUnits, WaterUnits);
                    if (waterAt(state, point + down) < WaterUnits && materialAt(world, point + down) == Material::Air)
                        face(result, 1, -1, local.y, local.z, local.x, WaterUnits, WaterUnits);
                    for (Cell offset : Neighbors) {
                        if (offset.y) continue;
                        const Cell adjacent = point + offset;
                        if (materialAt(world, adjacent) != Material::Air) continue;
                        const int exposedAbove = waterAt(state, adjacent);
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
