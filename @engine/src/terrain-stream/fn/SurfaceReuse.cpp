#include "terrain-stream/fn/SurfaceReuse.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-stream/constant/SurfaceBudget.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include <algorithm>
#include <unordered_set>

namespace derivean::engine::terrainStream {
namespace {
voxelGrid::VoxelIndex lowerCorner(const SurfaceSet::Tile& tile) {
    return tile->box.lower;
}

bool changedInside(const world::MatterSnapshot& before, const world::MatterSnapshot& after, world::SpaceBox halo) {
    for (const auto point : world::closedCandidates(before, halo)) {
        const auto& volume = before.fields->extents[point];
        if ((point >= after.fields->extents.size() ||
             volume.cornersMeters != after.fields->extents[point].cornersMeters) &&
            world::boxesOverlap(world::volumeBounds(volume), halo, true)) {
            return true;
        }
    }
    return false;
}
} // namespace

SurfaceSet::Tile reuseSurface(const SurfaceSet& previous, voxelGrid::VoxelIndex lower,
                              const voxelStream::Source& source) {
    const auto found = std::ranges::lower_bound(previous.tiles, lower, {}, lowerCorner);
    if (found == previous.tiles.end() || (*found)->box.lower != lower) {
        return {};
    }
    const auto& tile = **found;
    if (!tile.geometry || !source.matter || !source.material || !source.material->belongsTo(source.matter->fields)) {
        return {};
    }
    if (tile.source == source) {
        return *found;
    }
    if (tile.source.revision.runIdentity != source.revision.runIdentity ||
        tile.source.revision.revision >= source.revision.revision) {
        return {};
    }
    // Both surface builders read occupancy and exposure within this closed halo. Check both endpoints
    // by point ordinal so removal, insertion, a changed contact and reordered S04 bindings all count.
    const auto halo = voxelGrid::voxelSpaceBox(voxelGrid::haloBox(tile.box));
    const auto& before = *tile.source.matter;
    const auto& after = *source.matter;
    if (changedInside(before, after, halo) || changedInside(after, before, halo)) {
        return {};
    }
    // S04 remains revision-specific. An exposure ordinal must still name the same geometry in both columns.
    for (const auto& exposure : tile.geometry->exposures) {
        const auto point = exposure.point;
        if (point >= before.fields->extents.size() || point >= after.fields->extents.size() ||
            point >= source.material->size() ||
            before.fields->extents[point].cornersMeters != after.fields->extents[point].cornersMeters) {
            return {};
        }
    }
    return std::make_shared<const terrainDetail::SurfaceTile>(source, tile.box, tile.geometry, tile.faceCount,
                                                              tile.storageBytes, tile.singlePlane);
}

std::size_t uniqueSurfaceBytes(std::span<const SurfaceSet* const> sets) {
    std::unordered_set<const terrainDetail::SurfaceTile*> wrappers;
    std::unordered_set<const terrainDetail::SurfaceGeometry*> payloads;
    std::size_t bytes = 0;
    for (const auto* set : sets) {
        if (!set) {
            continue;
        }
        for (const auto& tile : set->tiles) {
            if (wrappers.insert(tile.get()).second) {
                bytes += sizeof(*tile);
                if (payloads.insert(tile->geometry.get()).second) {
                    bytes += tile->storageBytes - sizeof(*tile);
                }
            }
        }
    }
    return bytes;
}

bool addSurface(SurfaceSet& set, SurfaceSet::Tile tile, std::size_t preferredHits) {
    while (set.tiles.size() >= maximumSurfaceTiles || tile->storageBytes > maximumSurfaceBytes - set.storageBytes ||
           tile->faceCount > maximumSurfaceFaces - set.faceCount) {
        set.budgetExceeded = true;
        if (set.reusedCount <= preferredHits) {
            return false;
        }
        // Hits occupy the priority-ordered prefix. Discard its farthest member before sacrificing a
        // nearer incoming tile. The built suffix is re-sorted by address at publication.
        auto& farthest = set.tiles[--set.reusedCount];
        set.storageBytes -= farthest->storageBytes;
        set.faceCount -= farthest->faceCount;
        farthest.swap(set.tiles.back());
        set.tiles.pop_back();
    }
    set.storageBytes += tile->storageBytes;
    set.faceCount += tile->faceCount;
    set.tiles.push_back(std::move(tile));
    return true;
}

std::shared_ptr<const SurfaceSet> sortedSurface(SurfaceSet set) {
    std::ranges::sort(set.tiles, {}, lowerCorner);
    return std::make_shared<const SurfaceSet>(std::move(set));
}
} // namespace derivean::engine::terrainStream
