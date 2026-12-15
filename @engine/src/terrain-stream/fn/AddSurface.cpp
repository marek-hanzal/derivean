#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "terrain-surface/fn/SurfacePage.hpp"
#include <algorithm>

namespace derivean::engine::terrainStream {
namespace {
using terrainDetail::surfaceAtlasBytes;
using terrainDetail::surfaceFaceStrideBytes;
using terrainDetail::surfacePageOrigin;
using terrainDetail::surfaceTextureBound;
using voxelGrid::VoxelIndex;

std::uint32_t memberBit(VoxelIndex origin, VoxelIndex lower) {
    constexpr auto edge = terrainDetail::surfaceEdgeVoxels;
    const auto column = (lower.coordinateX - origin.coordinateX) / edge;
    const auto row = (lower.coordinateY - origin.coordinateY) / edge;
    const auto layer = (lower.coordinateZ - origin.coordinateZ) / edge;
    return 1U << static_cast<unsigned>(column + 2 * row + 4 * layer);
}

void changePage(SurfaceSet& plan, SurfacePageUsage& page, const terrainDetail::SurfaceTile& tile, std::uint32_t member,
                bool remove) {
    plan.faceBytes -= page.faces * surfaceFaceStrideBytes(page.textureBound);
    plan.atlasBytes -= surfaceAtlasBytes(page.textureBound, page.extraChannels);
    const auto bound = surfaceTextureBound(*tile.geometry);
    const auto extra = terrainDetail::surfaceExtraChannels(*tile.geometry);
    if (remove) {
        page.members &= ~member;
        page.faces -= tile.faceCount;
        page.textureBound -= bound;
        page.extraChannels -= extra;
        plan.storageBytes -= tile.storageBytes;
        plan.faceCount -= tile.faceCount;
    } else {
        page.members |= member;
        page.faces += tile.faceCount;
        page.textureBound += bound;
        page.extraChannels += extra;
        plan.storageBytes += tile.storageBytes;
        plan.faceCount += tile.faceCount;
    }
    plan.faceBytes += page.faces * surfaceFaceStrideBytes(page.textureBound);
    plan.atlasBytes += surfaceAtlasBytes(page.textureBound, page.extraChannels);
}

bool fits(const SurfaceSet& plan, const SurfacePageUsage& incoming, std::size_t count) {
    // All other pages either keep their old rows or lose members.
    return terrainDetail::surfaceAtlasHeight(incoming.textureBound, incoming.extraChannels) <=
               terrainDetail::maximumSurfaceAtlasHeight &&
           count <= maximumSurfaceTiles && plan.storageBytes <= maximumSurfaceBytes &&
           plan.faceBytes <= maximumSurfaceFaceBytes && plan.atlasBytes <= maximumSurfacePageBytes - plan.faceBytes;
}
} // namespace

bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile, std::size_t preferredHits) {
    if (!tile || !tile->geometry || tile->storageBytes > maximumSurfaceBytes || tile->faceCount > maximumSurfaceFaces) {
        set.budgetExceeded = true;
        return false;
    }
    const auto lower = tile->box.lower;
    const auto origin = surfacePageOrigin(lower);
    const auto member = memberBit(origin, lower);
    const auto existing = set.pages.find(origin);
    auto incoming = existing == set.pages.end() ? SurfacePageUsage{} : existing->second;
    if (incoming.members & member) {
        return false;
    }

    // Price the entire affected page, including earlier neighbours. Most additions
    // touch one stack value. Only a proposed eviction needs another page record.
    SurfaceSet plan;
    plan.storageBytes = set.storageBytes;
    plan.faceCount = set.faceCount;
    plan.faceBytes = set.faceBytes;
    plan.atlasBytes = set.atlasBytes;
    changePage(plan, incoming, *tile, member, false);
    auto retained = set.reusedCount;
    while (!fits(plan, incoming, set.tiles.size() - (set.reusedCount - retained) + 1)) {
        set.budgetExceeded = true;
        if (retained <= preferredHits) {
            return false;
        }
        const auto& farthest = *set.tiles[--retained];
        const auto key = surfacePageOrigin(farthest.box.lower);
        auto& page = key == origin ? incoming : plan.pages.try_emplace(key, set.pages.at(key)).first->second;
        changePage(plan, page, farthest, memberBit(key, farthest.box.lower), true);
    }

    // Reserve before mutating the admitted set. The normal worker reserves once
    // for the whole sweep. On failure no earlier hit or accounting entry is lost.
    if (retained == set.reusedCount && set.tiles.size() == set.tiles.capacity()) {
        set.tiles.reserve(std::min(maximumSurfaceTiles, 2 * set.tiles.size() + 1));
    }
    set.pages.insert_or_assign(origin, incoming);
    for (const auto& [key, page] : plan.pages) {
        if (page.members) {
            set.pages.at(key) = page;
        } else {
            set.pages.erase(key);
        }
    }
    while (retained < set.reusedCount) {
        auto& farthest = set.tiles[--set.reusedCount];
        farthest.swap(set.tiles.back());
        set.tiles.pop_back();
    }
    set.tiles.push_back(std::move(tile));
    set.storageBytes = plan.storageBytes;
    set.faceCount = plan.faceCount;
    set.faceBytes = plan.faceBytes;
    set.atlasBytes = plan.atlasBytes;
    return true;
}
} // namespace derivean::engine::terrainStream
