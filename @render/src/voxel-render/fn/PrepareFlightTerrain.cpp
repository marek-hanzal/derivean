#include "voxel-render/fn/PrepareFlightTerrain.hpp"
#include "terrain-detail/schema/Coverage.hpp"
#include "voxel-material/fn/SelectVoxelMaterial.hpp"
#include "voxel-render/fn/FlightInterfaces.hpp"
#include "voxel-render/fn/PrepareFlightPages.hpp"
#include "voxel-render/fn/PrepareVoxelTerrain.hpp"
#include "voxel-render/fn/VoxelAtlas.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>
#include <unordered_set>

namespace derivean::render {
namespace {
using Region = engine::terrainDetail::Region;
using MaterialTable = std::unordered_map<std::uint32_t, VoxelMaterialTexture>;

std::optional<std::array<float, 3>> coordinates(world::Vector3Double position) {
    std::array result{static_cast<float>(position.coordinateX), static_cast<float>(position.coordinateY),
                      static_cast<float>(position.coordinateZ)};
    if (!std::ranges::all_of(result, [](float value) {
            return std::isfinite(value);
        })) {
        return std::nullopt;
    }
    return result;
}

std::expected<std::shared_ptr<const FlightRegion>, std::string> prepareRegion(
    const std::shared_ptr<const Region>& region, const engine::planetRun::MaterialColumn& column,
    MaterialTable& materials, std::span<const std::uint32_t> sourcePairs) {
    auto result = std::make_shared<FlightRegion>();
    result->source = region;
    result->triangles.reserve(region->triangles.size());
    for (const auto& triangle : region->triangles) {
        if (triangle.point >= column.size()) {
            return std::unexpected("A flight surface point is absent from the committed S04 column");
        }
        auto [material, inserted] = materials.try_emplace(triangle.point);
        if (inserted) {
            // One S01 point supplies the entire patch. Its positive area cancels from the component ranking.
            const engine::voxelGrid::ExposedContribution contribution{triangle.point, 1};
            const auto selected = selectVoxelMaterial({&contribution, 1}, column);
            if (!selected) {
                return std::unexpected(selected.error());
            }
            if (!*selected || !validTexture((**selected).texture)) {
                return std::unexpected("Flight terrain surface has no optical material");
            }
            material->second = (**selected).texture;
        }
        const auto normal = coordinates(triangle.outward);
        if (!normal || std::abs(world::computeVectorLengthSquared(triangle.outward) - 1) > 1e-6) {
            return std::unexpected("Flight terrain requires unit outward normals");
        }
        FlightTriangle instance{{}, *normal, material->second, sourcePairs[result->triangles.size()]};
        for (std::size_t corner = 0; corner < 3; ++corner) {
            const auto offset =
                coordinates(world::subtractVectors(triangle.cornersMeters[corner], region->originMeters));
            if (!offset) {
                return std::unexpected("Unrepresentable flight terrain corner");
            }
            instance.cornersMeters[corner] = *offset;
        }
        result->triangles.push_back(instance);
    }
    return result;
}

std::expected<void, std::string> prepareNative(FlightTerrain& terrain, const engine::voxelStream::Source& source,
                                               const engine::voxelStream::Frame& frame, const FlightTerrain* previous) {
    if (frame.source != source || !frame.collision || !frame.error.empty()) {
        return std::unexpected("Native flight detail requires the matching complete region and collision frame");
    }
    std::vector<engine::voxelGrid::GeometryView> geometries;
    geometries.reserve(frame.regions.size());
    for (const auto& entry : frame.regions) {
        if (entry.status != engine::voxelStream::RegionStatus::ready || !entry.product || !entry.product->geometry ||
            entry.product->geometry->matter != source.matter) {
            return std::unexpected("Unavailable native region in completed flight frame");
        }
        geometries.push_back(entry.product->geometry);
    }
    terrain.nativeGeometry.assign(geometries.begin(), geometries.end());
    terrain.nativeMaterial = source.material;
    if (previous && previous->native && previous->revision == terrain.revision &&
        previous->nativeMaterial.lock() == source.material &&
        std::ranges::equal(previous->nativeGeometry, geometries, [](const auto& old, const auto& current) {
            return old.lock() == current;
        })) {
        terrain.native = previous->native;
        return {};
    }
    auto prepared = prepareVoxelTerrain(geometries, *source.material, VoxelBinding::flight);
    if (!prepared) {
        return std::unexpected(prepared.error());
    }
    terrain.native = previous && previous->native && *previous->native == **prepared ? previous->native : *prepared;
    return {};
}
} // namespace

std::expected<std::shared_ptr<const FlightTerrain>, std::string> prepareFlightTerrain(
    const engine::terrainDetail::Coverage& coverage, std::span<const std::size_t> visibleRegions,
    const engine::voxelStream::Frame* nativeFrame, const FlightTerrain* previous,
    std::span<const FlightTile> surfaceTiles) {
    const auto& source = coverage.source;
    if (!source.matter || !source.matter->fields || !source.material ||
        source.matter->fields->revision != source.revision.revision ||
        !source.material->belongsTo(source.matter->fields)) {
        return std::unexpected("Flight terrain requires S01 and S04 from the same committed revision");
    }
    auto terrain = std::make_shared<FlightTerrain>();
    terrain->revision = source.revision;
    std::unordered_map<const Region*, std::shared_ptr<const FlightRegion>> reusable;
    if (previous && previous->revision.runIdentity != source.revision.runIdentity) {
        previous = nullptr;
    }
    if (previous) {
        reusable.reserve(previous->regions.size());
        for (const auto& region : previous->regions) {
            reusable.emplace(region->source.get(), region);
        }
    }
    const auto interfaces = prepareFlightInterfaces(coverage, previous ? previous->interfaces : nullptr);
    if (!interfaces) {
        return std::unexpected(interfaces.error());
    }
    terrain->interfaces = *interfaces;
    MaterialTable materials;
    std::unordered_set<const Region*> selected;
    terrain->regions.reserve(visibleRegions.size());
    for (const auto index : visibleRegions) {
        if (index >= coverage.regions.size() || !coverage.regions[index] ||
            !selected.insert(coverage.regions[index].get()).second) {
            return std::unexpected("Invalid or duplicate visible flight region");
        }
        const auto& region = coverage.regions[index];
        const auto cached = reusable.find(region.get());
        const auto& sources = terrain->interfaces->sources[index];
        // An unchanged region can gain or lose an adjacent coplanar surface in another region.
        if (cached != reusable.end() &&
            (previous->interfaces == terrain->interfaces ||
             std::ranges::equal(cached->second->triangles, sources, {}, &FlightTriangle::sourcePair))) {
            terrain->regions.push_back(cached->second);
            continue;
        }
        auto prepared = prepareRegion(region, *source.material, materials, sources);
        if (!prepared) {
            return std::unexpected(prepared.error());
        }
        terrain->regions.push_back(std::move(*prepared));
    }
    if (nativeFrame) {
        auto prepared = prepareNative(*terrain, source, *nativeFrame, previous);
        if (!prepared) {
            return std::unexpected(prepared.error());
        }
    }
    if (const auto pages = prepareFlightPages(*terrain, coverage, surfaceTiles, nativeFrame, previous); !pages) {
        return std::unexpected(pages.error());
    }
    return terrain;
}
} // namespace derivean::render
