#include "game/type/TerrainCover.hpp"
#include "game/type/WorldProjection.hpp"
#include "particles/type/VoxelContact.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <tuple>

namespace derivean {
namespace {

constexpr Cell Up{0, 1, 0};

bool supportsCover(Material material) {
    const Matter phase = materialInfo(material).matter;
    return phase == Matter::Solid || phase == Matter::Granular || material::voxelIsMolten(material);
}

bool openForCover(const Game& game, Cell p) {
    return materialAt(game.world, p) == Material::Air && waterAt(game.water, p) == 0;
}

void dirtyCover(std::unordered_set<Cell, CellHash>& dirty, Cell surface) {
    const Cell chunk = chunkOf(surface);
    dirty.insert(chunk);
    const Cell offset = surface - chunk * ChunkSide;
    if (offset.x == 0) dirty.insert(chunk - Cell{1, 0, 0});
    if (offset.x == ChunkSide - 1) dirty.insert(chunk + Cell{1, 0, 0});
    if (offset.z == 0) dirty.insert(chunk - Cell{0, 0, 1});
    if (offset.z == ChunkSide - 1) dirty.insert(chunk + Cell{0, 0, 1});
}

auto primaryLayer(auto& layers) {
    return std::max_element(layers.begin(), layers.end(), [](const auto& a, const auto& b) {
        return std::tie(a.layer.steps, a.ecef.x, a.ecef.y, a.ecef.z) <
               std::tie(b.layer.steps, b.ecef.x, b.ecef.y, b.ecef.z);
    });
}

std::optional<geometry::Vec3> consumeProjection(TerrainCoverProjection& projection, Cell surface, Material material) {
    const auto found = projection.projected.find(surface);
    if (found == projection.projected.end() || found->second.front().layer.material != material) return std::nullopt;
    auto& layers = found->second;
    const auto winner = primaryLayer(layers);
    const geometry::Vec3 origin = winner->ecef;
    for (auto entry = layers.begin(); entry != layers.end(); ++entry) {
        if (entry != winner) projection.distant.push_back(std::move(*entry));
    }
    projection.projected.erase(found);
    return origin;
}

struct DepositChanges {
    std::vector<Cell> solids;
    std::unordered_set<Cell, CellHash> dirty;
    TerrainEditOrigins origins;
};

int apply(Game& game, CoverDeposit deposit, Material material, DepositChanges& changes) {
    Cell surface = deposit.surface;
    if (deposit.sixteenths <= 0 || !known(game.world, chunkOf(surface)) ||
        !supportsCover(materialAt(game.world, surface))) return 0;
    const SurfaceCover previous = coverAt(game.world.cover, surface);
    if (previous.steps && !coverSupportedBy(materialAt(game.world, surface), material)) return 0;
    int accepted = 0;
    SurfaceCover resident = previous;
    std::optional<geometry::Vec3> origin;
    const auto setLayer = [&](SurfaceCover layer) {
        layer = normalizeCover(layer);
        setCover(game.world.cover, surface, layer);
        if (origin) game.coverProjection.projected[surface].push_back({*origin, layer});
        dirtyCover(changes.dirty, surface);
    };
    while (accepted < deposit.sixteenths && openForCover(game, surface + Up)) {
        const int add = std::min(deposit.sixteenths - accepted, CoverSteps - int(resident.steps));
        const SurfaceCover combined = mergeSurfaceCover(resident, material, add);
        if (int(combined.steps) < CoverSteps) {
            setLayer(combined);
            resident = combined;
            accepted += add;
            break;
        }
        if (game.physics.overlapsMovingVoxel(surface + Up)) {
            // Moving bodies can delay promotion. Keep the part that still fits in this layer.
            const int partial = add - 1;
            if (partial > 0) {
                resident = mergeSurfaceCover(resident, material, partial);
                setLayer(resident);
                accepted += partial;
            }
            break;
        }
        if (!origin && resident.steps) origin = consumeProjection(game.coverProjection, surface, resident.material);
        surface = surface + Up;
        setVoxel(game.world, surface, combined.material);
        changes.solids.push_back(surface);
        if (origin) {
            *origin = *origin + geometry::normalized(*origin) * double(VoxelSize);
            changes.origins.insert_or_assign(surface, *origin);
        }
        accepted += add;
        resident = SurfaceCover{};
    }
    return accepted;
}

void publishCoverMeshes(Game& game, const std::unordered_set<Cell, CellHash>& dirty) {
    for (Cell key : dirty) {
        if (!game.dirtyTerrain.contains(key) && game.world.chunks.contains(key)) game.view.queue.push_back(key);
    }
}

Cell projectedCell(const geometry::TangentAnchor& anchor, geometry::Vec3 ecef) {
    const geometry::Vec3 local = geometry::ecefToLocal(anchor, ecef);
    return cellAt({local.x, local.y, local.z});
}

} // namespace

std::optional<Cell> coverSurface(const Game& game, int x, int z) {
    const Cell key = chunkOf({x, 0, z});
    const auto column = game.stream.columns.find(key);
    if (column == game.stream.columns.end() || !column->second.resolved) return std::nullopt;
    std::optional<Cell> highest;
    for (auto level = column->second.levels.rbegin(); level != column->second.levels.rend(); ++level) {
        if (highest && *level <= chunkOf(*highest).y) continue;
        if (const auto p = highestVoxel(game.world, {key.x, *level, key.z}, x, z)) highest = p;
    }
    if (!highest || !supportsCover(materialAt(game.world, *highest)) || !openForCover(game, *highest + Up))
        return std::nullopt;
    return highest;
}

std::optional<geometry::Vec3> projectedCoverOrigin(const Game& game, Cell surface) {
    const auto found = game.coverProjection.projected.find(surface);
    if (found == game.coverProjection.projected.end() || found->second.empty()) return std::nullopt;
    const SurfaceCover cover = coverAt(game.world.cover, surface);
    if (!cover.steps || cover.material != found->second.front().layer.material) return std::nullopt;
    return primaryLayer(found->second)->ecef;
}

int depositCover(Game& game, Cell surface, Material material, int sixteenths) {
    CoverDeposit deposit{surface, sixteenths};
    depositCover(game, material, std::span<CoverDeposit>(&deposit, 1));
    return deposit.sixteenths;
}

void depositCover(Game& game, Material material, std::span<CoverDeposit> deposits) {
    if (!supportsCover(material)) {
        for (CoverDeposit& deposit : deposits) deposit.sixteenths = 0;
        return;
    }
    DepositChanges changes;
    for (CoverDeposit& deposit : deposits) deposit.sixteenths = apply(game, deposit, material, changes);
    markTerrainChanged(game, changes.solids, changes.origins.empty() ? nullptr : &changes.origins);
    publishCoverMeshes(game, changes.dirty);
}

void reanchorTerrainCover(Game& game, const geometry::TangentAnchor& previous) {
    auto& [distant, pending, projected] = game.coverProjection;
    for (auto& [key, covers] : pending)
        distant.insert(distant.end(), std::make_move_iterator(covers.begin()), std::make_move_iterator(covers.end()));
    pending.clear();
    for (const auto& [chunk, covers] : game.world.cover) {
        for (const auto& [index, layer] : covers) {
            const Cell support = chunk * ChunkSide + coverOffset(index);
            const auto known = projected.find(support);
            if (known != projected.end() && !known->second.empty() && known->second.front().layer.material == layer.material) {
                // Discrete regridding may put two old layers on one local face. Preserve their
                // original positions, and give any newly deposited mass to the visible layer.
                auto& origins = known->second;
                primaryLayer(origins)->layer = layer;
                distant.insert(distant.end(), std::make_move_iterator(origins.begin()), std::make_move_iterator(origins.end()));
                continue;
            }
            const Position local = cellCenter(support);
            distant.push_back({geometry::localToEcef(previous, local[0], local[1], local[2]), layer});
        }
    }
    projected.clear();
    game.world.cover.clear();

    std::erase_if(distant, [&](const StashedTerrainCover& entry) {
        if (!withinLocalProjection(game.anchor, entry.ecef)) return false;
        const Cell local = projectedCell(game.anchor, entry.ecef);
        pending[chunkOf({local.x, 0, local.z})].push_back(entry);
        return true;
    });
}

void restoreTerrainCover(Game& game) {
    auto& projection = game.coverProjection;
    auto& pending = projection.pending;
    if (pending.empty() || game.stream.loaded.empty()) return;
    std::unordered_set<Cell, CellHash> dirty;
    std::unordered_set<Cell, CellHash> checked;
    for (const LoadedChunk& chunk : game.stream.loaded) {
        const Cell key{chunk.key.x, 0, chunk.key.z};
        const auto found = pending.find(key);
        if (found == pending.end()) continue;
        if (!checked.insert(key).second) continue;
        std::erase_if(found->second, [&](const StashedTerrainCover& entry) {
            const Cell local = projectedCell(game.anchor, entry.ecef);
            // Support caves/overhangs & molten substrates by checking local.y +/- 1 before column top.
            std::optional<Cell> surface;
            for (int dy : {0, -1, 1}) {
                const Cell cand{local.x, local.y + dy, local.z};
                if (!known(game.world, chunkOf(cand)) || !known(game.world, chunkOf(cand + Up))) continue;
                if (coverSupportedBy(materialAt(game.world, cand), entry.layer.material) && openForCover(game, cand + Up)) {
                    surface = cand;
                    break;
                }
            }
            if (!surface) {
                surface = coverSurface(game, local.x, local.z);
                if (!surface || std::abs(surface->y - local.y) > 1
                    || !coverSupportedBy(materialAt(game.world, *surface), entry.layer.material)) return false;
            }
            // An aliased layer buried by a promoted edit stays at its original position. It
            // can become visible when another anchor separates the columns.
            if (surface->y > local.y && materialAt(game.world, *surface) == entry.layer.material &&
                game.localEditKeys.contains(*surface)) return false;
            const auto current = coverAt(game.world.cover, *surface);
            if (current.steps && current.material != entry.layer.material) return false;
            if (entry.layer.steps > current.steps) {
                setCover(game.world.cover, *surface, entry.layer);
                dirtyCover(dirty, *surface);
                if (materialInfo(entry.layer.material).matter != Matter::Liquid)
                    game.dirtyColliders.insert(chunkOf(*surface));
                if (material::voxelIsMolten(entry.layer.material) || entry.layer.thermal > 0)
                    wakeLavaCell(game.viscousLava, *surface);
            }
            projection.projected[*surface].push_back(entry);
            return true;
        });
        if (found->second.empty()) pending.erase(found);
    }
    publishCoverMeshes(game, dirty);
}

} // namespace derivean
