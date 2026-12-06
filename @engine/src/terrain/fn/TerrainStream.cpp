// Cohesive asynchronous voxel column planning, publication and localized refresh (about 300 lines).
#include "terrain/type/TerrainStream.hpp"
#include "geometry/fn/CubedSphere.hpp"
#include "geomorphology/fn/CascadeSample.hpp"
#include "nature/service/Nature.hpp"
#include "particles/type/VoxelContact.hpp"
#include "planet/fn/WorldQuery.hpp"
#include "terrain/fn/Terrain.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <utility>

namespace derivean {
namespace {

constexpr double CommitBudgetMs = 0.6;
constexpr int ReplanCalls = 8;
constexpr int MaxDrops = 32;
constexpr double StreamSpeed = 100.0;

using Clock = std::chrono::steady_clock;

int chebyshev(Cell a, Cell b) { return std::max(std::abs(a.x - b.x), std::abs(a.z - b.z)); }
Cell columnOf(Cell chunk) { return {chunk.x, 0, chunk.z}; }

double groundAtColumn(const planet::World& world, const geometry::TangentAnchor& anchor, Cell column, planet::QueryHint& hint) {
    const double lx = (column.x + 0.5) * ChunkMeters, lz = (column.z + 0.5) * ChunkMeters;
    const geometry::Vec3 u = geometry::normalized(anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
    return terrain::solidSurface(planet::samplePlanetTerrain(world, u, &hint));
}

void drop(TerrainStream& stream, VoxelWorld& world, Cell column, StreamColumn& state) {
    for (int level : state.levels) {
        const Cell key{column.x, level, column.z};
        unloadChunk(world, key);
        stream.dropped.push_back(key);
    }
    world.streamed->sky.erase(column);
}

void commit(TerrainStream& stream, VoxelWorld& world, ColumnResult&& result) {
    if (result.epoch != stream.epoch) return;
    const Cell column{result.x, 0, result.z};
    const auto found = stream.columns.find(column);
    if (found == stream.columns.end() || found->second.ticket != result.ticket) return;
    StreamColumn& state = found->second;
    state.ticket = 0;
    const bool refresh = std::exchange(state.refreshing, false);
    if (refresh && state.requestedEditRevision != state.editRevision) {
        // A brush edit made during sampling still belongs in the column being rebuilt.
        state.dirty = true;
        stream.planned = false;
        return;
    }
    if (result.cascadeRevision < state.cascadeRevision) {
        // Reject stale completed jobs that sampled an older cascade tile view for this column.
        state.dirty = true;
        stream.planned = false;
        return;
    }
    state.cascadeRevision = std::max(state.cascadeRevision, result.cascadeRevision);
    if (state.dirty) stream.planned = false;
    for (ColumnChunk& chunk : result.chunks) {
        ChunkVoxels& voxels = chunk.voxels;
        const bool knownChunk = world.streamed->loaded.contains(voxels.key);
        const Cell key = voxels.key;
        if (knownChunk && !refresh) continue;
        const uint8_t openFaces = voxels.openFaces;
        const bool occupied = voxels.occupied != 0;
        if (knownChunk) {
            if (!replaceChunk(world, std::move(voxels))) continue;
        } else {
            state.levels.push_back(key.y);
            loadChunk(world, std::move(voxels));
        }
        stream.loaded.push_back({key, openFaces, occupied, chunk.meshed, std::move(chunk.faces), refresh});
        ++stream.builtChunks;
    }
    ++stream.builtColumns;
    stream.builtMs += result.milliseconds;
    if (result.surface) {
        state.resolved = true;
        state.surfaceTicket = result.ticket;
        state.low = result.low;
        state.high = result.high;
        world.streamed->sky[column] = result.sky;
    }
    stream.generationMs += result.milliseconds;
}

void submit(TerrainStream& stream, Nature& nature, const geometry::TangentAnchor& anchor, const EditStore& edits,
            Cell column, StreamColumn& state, bool surface, int low, int high, int floorLevel, bool refresh = false) {
    ColumnRequest request{column.x, column.z, ++stream.tickets, stream.epoch, anchor, surface, low, high, floorLevel, true, {}};
    for (int z = -1; z <= 1; ++z)
        for (int x = -1; x <= 1; ++x)
            if (x || z) request.mesh &= !edits.levels.contains(column + Cell{x, 0, z});
    if (const auto levels = edits.levels.find(column); levels != edits.levels.end()) {
        for (int level : levels->second) {
            if (!surface && (level == low - 1 || level == high + 1)) request.mesh = false;
            if (surface || (level >= low && level <= high))
                request.edits.emplace_back(level, *edits.chunks.at({column.x, level, column.z}));
        }
    }
    if (refresh) request.refreshLevels = state.levels;
    request.cascade = nature.sphere.cascade;
    request.cascadeRevision = nature.sphere.cascade ? nature.sphere.cascade->cascadeRevision() : 0u;
    if (surface) state.dirty = false;
    state.refreshing = refresh;
    state.requestedEditRevision = state.editRevision;
    state.requestedCascadeRevision = request.cascadeRevision;
    state.ticket = request.ticket;
    ++stream.flying;
    nature.crew->submit([planet = nature.planetSnapshot, box = stream.finished, request = std::move(request)] {
        box->post(generateColumn(*planet, request));
    });
}

bool reachMissing(const VoxelWorld& world, Cell column, Cell here, int& low, int& high) {
    low = here.y + ReachRadius + 1;
    high = here.y - ReachRadius - 1;
    for (int level = here.y - ReachRadius; level <= here.y + ReachRadius; ++level) {
        if (known(world, {column.x, level, column.z})) continue;
        low = std::min(low, level);
        high = std::max(high, level);
    }
    return high >= low;
}

void trim(TerrainStream& stream, VoxelWorld& world, const EditStore& edits, Cell column, StreamColumn& state, Cell here) {
    const auto edited = edits.levels.find(column);
    const bool near = chebyshev(column, here) <= ReachRadius + 2;
    std::erase_if(state.levels, [&](int level) {
        if (level >= state.low && level <= state.high) return false;
        if (near && std::abs(level - here.y) <= ReachRadius + 2) return false;
        if (edited != edits.levels.end() && std::find(edited->second.begin(), edited->second.end(), level) != edited->second.end())
            return false;
        const Cell key{column.x, level, column.z};
        unloadChunk(world, key);
        stream.dropped.push_back(key);
        return true;
    });
}

size_t capacity(const Nature& nature) { return 2 * size_t(nature.crew->threads()) + 2; }

void order(TerrainStream& stream, Nature& nature, const geometry::TangentAnchor& anchor, const EditStore& edits,
           Cell here, int floorLevel) {
    while (!stream.backlog.empty() && stream.flying < capacity(nature)) {
        const BacklogColumn item = stream.backlog.back();
        stream.backlog.pop_back();
        auto found = stream.columns.find(item.column);
        if (item.refresh) {
            if (found == stream.columns.end() || !found->second.dirty || found->second.ticket) continue;
        } else {
            if (found != stream.columns.end() && (found->second.resolved || found->second.ticket)) continue;
            if (found == stream.columns.end()) found = stream.columns.try_emplace(item.column).first;
        }
        StreamColumn& state = found->second;
        // Reuse ground already computed in plan() instead of re-sampling terrain a second time.
        state.ground = item.ground;
        const bool reach = chebyshev(item.column, here) <= ReachRadius;
        submit(stream, nature, anchor, edits, item.column, state, true, reach ? here.y - ReachRadius : 0,
               reach ? here.y + ReachRadius : -1, floorLevel, item.refresh);
    }
}

void plan(TerrainStream& stream, Nature& nature, const geometry::TangentAnchor& anchor, VoxelWorld& world,
          const EditStore& edits, Position feet, Cell here, double speed) {
    int drops = 0;
    for (auto it = stream.columns.begin(); it != stream.columns.end();) {
        StreamColumn& state = it->second;
        const bool far = chebyshev(it->first, here) > KeepRadius || feet[1] - state.ground > KeepHeight;
        if (far && drops < MaxDrops) {
            drop(stream, world, it->first, state);
            it = stream.columns.erase(it);
            ++drops;
            continue;
        }
        if (state.resolved && !far) trim(stream, world, edits, it->first, state, here);
        ++it;
    }
    stream.planned = drops < MaxDrops;

    struct WantedCol {
        int dist2;
        BacklogColumn item;
    };
    std::vector<WantedCol> wanted;
    stream.missing = 0;
    planet::QueryHint hint{};
    for (int dz = -LoadRadius; dz <= LoadRadius; ++dz)
        for (int dx = -LoadRadius; dx <= LoadRadius; ++dx) {
            const Cell column{here.x + dx, 0, here.z + dz};
            const auto found = stream.columns.find(column);
            if (found != stream.columns.end() && found->second.resolved) {
                if (found->second.dirty && !found->second.ticket) {
                    const double ground = groundAtColumn(nature.sphere, anchor, column, hint);
                    wanted.push_back({dx * dx + dz * dz, {column, float(ground), true}});
                    continue;
                }
                int low, high;
                if (!found->second.ticket && chebyshev(column, here) <= ReachRadius && stream.flying < capacity(nature) &&
                    reachMissing(world, column, here, low, high))
                    submit(stream, nature, anchor, edits, column, found->second, false, low, high, world.voidLevel);
                continue;
            }
            const double ground = groundAtColumn(nature.sphere, anchor, column, hint);
            if (feet[1] - ground > LoadHeight) continue;
            ++stream.missing;
            if (found == stream.columns.end() || (!found->second.resolved && !found->second.ticket)) {
                wanted.push_back({dx * dx + dz * dz, {column, float(ground)}});
            }
        }
    stream.backlog.clear();
    if (speed > StreamSpeed) return;
    std::sort(wanted.begin(), wanted.end(), [](const auto& a, const auto& b) { return a.dist2 > b.dist2; });
    for (const auto& w : wanted) stream.backlog.push_back(w.item);
}

} // namespace

void advanceStream(TerrainStream& stream, Nature& nature, const geometry::TangentAnchor& anchor, uint64_t epoch,
                   VoxelWorld& world, const EditStore& edits, Position feet, double speed) {
    stream.epoch = epoch;
    stream.generationMs = 0;
    for (ColumnResult& result : stream.finished->collect()) {
        --stream.flying;
        if (result.epoch == stream.epoch) stream.arrived.push_back(std::move(result));
    }
    const auto start = Clock::now();
    while (!stream.arrived.empty()) {
        commit(stream, world, std::move(stream.arrived.front()));
        stream.arrived.pop_front();
        if (std::chrono::duration<double, std::milli>(Clock::now() - start).count() > CommitBudgetMs) break;
    }

    const Cell here = chunkOf(cellAt(feet));
    if (!stream.planned || here != stream.center || ++stream.calls % ReplanCalls == 0) {
        stream.center = here;
        plan(stream, nature, anchor, world, edits, feet, here, speed);
    }
    order(stream, nature, anchor, edits, here, world.voidLevel);
}

void resetStream(TerrainStream& stream, VoxelWorld& world, uint64_t newEpoch) {
    for (auto& [column, state] : stream.columns) drop(stream, world, column, state);
    stream.columns.clear();
    stream.backlog.clear();
    stream.arrived.clear();
    stream.planned = false;
    stream.missing = 0;
    stream.epoch = newEpoch;
}

void noteEdited(TerrainStream& stream, Cell chunk) {
    const auto found = stream.columns.find(columnOf(chunk));
    if (found == stream.columns.end()) return;
    ++found->second.editRevision;
    auto& levels = found->second.levels;
    if (std::find(levels.begin(), levels.end(), chunk.y) == levels.end()) levels.push_back(chunk.y);
}

void invalidateTerrain(TerrainStream& stream, std::span<const TerrainRegion> regions) {
    if (regions.empty()) return;
    for (auto& [key, column] : stream.columns) {
        if (!std::any_of(regions.begin(), regions.end(), [&](TerrainRegion r) {
            return overlaps(r, key, ChunkMeters, VoxelSize);
        })) continue;
        column.dirty = true;
        stream.planned = false;
    }
}

void invalidateTerrainForCascadeTiles(TerrainStream& stream, const geometry::TangentAnchor& anchor,
                                      std::span<const geometry::TileKey> tileKeys,
                                      uint64_t newCascadeRevision, bool fullReset) {
    if (!fullReset && tileKeys.empty()) return;
    for (auto& [key, column] : stream.columns) {
        bool hit = fullReset;
        if (!hit) {
            const double xMin = double(key.x) * ChunkMeters - double(VoxelSize);
            const double xMax = double(key.x + 1) * ChunkMeters + double(VoxelSize);
            const double zMin = double(key.z) * ChunkMeters - double(VoxelSize);
            const double zMax = double(key.z + 1) * ChunkMeters + double(VoxelSize);
            const double xMid = 0.5 * (xMin + xMax);
            const double zMid = 0.5 * (zMin + zMax);
            const std::array<std::pair<double, double>, 5> pts{{
                {xMid, zMid}, {xMin, zMin}, {xMax, zMin}, {xMin, zMax}, {xMax, zMax},
            }};
            for (const auto& [lx, lz] : pts) {
                const geometry::Vec3 u = geometry::normalized(
                    anchor.up * anchor.radius + anchor.east * lx + anchor.south * lz);
                for (const geometry::TileKey tk : tileKeys) {
                    if (geometry::isValidTileKey(tk) && geometry::tileKeyForUnitDir(u, tk.level) == tk) {
                        hit = true;
                        break;
                    }
                }
                if (hit) break;
            }
        }
        if (hit) {
            column.dirty = true;
            column.cascadeRevision = std::max(column.cascadeRevision, newCascadeRevision);
            stream.planned = false;
        }
    }
}

bool refreshedTerrain(const TerrainStream& stream) {
    return std::none_of(stream.columns.begin(), stream.columns.end(), [&](const auto& entry) {
        return chebyshev(entry.first, stream.center) <= LoadRadius &&
               (entry.second.dirty || entry.second.refreshing);
    });
}

} // namespace derivean
