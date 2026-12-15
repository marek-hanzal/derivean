#include "terrain-detail/fn/BuildCoverage.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-boundary/fn/Exterior.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <tuple>

namespace derivean::engine::terrainDetail {
namespace {
constexpr double nativeEdgeMeters = voxelGrid::RegionEdgeVoxels * voxelGrid::VoxelEdgeMeters;

world::Vector3Double regionOrigin(RegionIdentifier identifier) {
    const auto side = std::ldexp(nativeEdgeMeters, static_cast<int>(identifier.level));
    const auto center = [side](std::int64_t index) {
        return (static_cast<double>(index) + 0.5) * side;
    };
    const auto coordinate = identifier.coordinate;
    return {center(coordinate.coordinateX), center(coordinate.coordinateY), center(coordinate.coordinateZ)};
}

world::SpaceBox triangleBounds(std::span<const Triangle> triangles) {
    const auto first = triangles.front().cornersMeters.front();
    world::SpaceBox bounds{first, first};
    for (const auto& triangle : triangles) {
        for (const auto vertex : triangle.cornersMeters) {
            for (auto axis : world::coordinateAxes) {
                bounds.lowerMeters.*axis = std::min(bounds.lowerMeters.*axis, vertex.*axis);
                bounds.upperMeters.*axis = std::max(bounds.upperMeters.*axis, vertex.*axis);
            }
        }
    }
    return bounds;
}

RegionRevision appearanceRevision(const voxelStream::Source& source, const voxelStream::Source& previous,
                                  const Region& original) {
    // All inputs to S09b's optical selection for one exposed S01 point. No approximate
    // comparison of temperature or phase volumes, including in an otherwise stationary frame.
    auto revision = original.revision;
    const auto optical = [](const auto& component) {
        return std::tie(component.component, component.solidVolumeCubicMeters, component.liquidVolumeCubicMeters);
    };
    for (const auto& triangle : original.triangles) {
        const auto& current = source.material->at(triangle.point);
        const auto& prior = previous.material->at(triangle.point);
        if (current.temperatureKelvin != prior.temperatureKelvin) {
            revision.thermal = source.revision.revision;
        }
        if (!std::ranges::equal(current.components, prior.components, std::ranges::equal_to{}, optical, optical)) {
            revision.material = source.revision.revision;
        }
    }
    return revision;
}

std::expected<RegionIdentifier, std::string> identifyRegion(const world::MaterialVolume& volume) {
    const auto [lower, upper] = world::volumeBounds(volume);
    double side = nativeEdgeMeters;
    unsigned level = 0;
    for (auto axis : world::coordinateAxes) {
        if (std::max(std::abs(lower.*axis), std::abs(upper.*axis)) >= 0x1p50) {
            return std::unexpected("Terrain exceeds the native exact coordinate range");
        }
        while (side < upper.*axis - lower.*axis) {
            side *= 2;
            ++level;
        }
    }
    const auto ordinal = [&](auto axis) {
        return static_cast<std::int64_t>(std::floor(std::midpoint(lower.*axis, upper.*axis) / side));
    };
    return RegionIdentifier{
        {ordinal(world::coordinateAxes[0]), ordinal(world::coordinateAxes[1]), ordinal(world::coordinateAxes[2])},
        level};
}

using RegionHandle = std::shared_ptr<const Region>;

RegionHandle buildRegion(const voxelStream::Source& source, RegionIdentifier identifier,
                         std::vector<Triangle> triangles, const Coverage* previous, const RegionHandle& original) {
    // An empty batch references an intact region. Only its optical inputs need comparison.
    const auto current = source.revision.revision;
    RegionRevision revision{current, current, current};
    if (original && (triangles.empty() || std::ranges::equal(triangles, original->triangles, std::ranges::equal_to{},
                                                             &Triangle::point, &Triangle::point))) {
        revision = appearanceRevision(source, previous->source, *original);
        if (!triangles.empty() && triangles != original->triangles) {
            revision.geometry = current;
        } else if (revision == original->revision) {
            return original;
        } else if (triangles.empty()) {
            triangles = original->triangles;
        }
    }
    return std::make_shared<const Region>(
        Region{identifier, revision, regionOrigin(identifier), triangleBounds(triangles), std::move(triangles)});
}

// A moved or renumbered owner can uncover a neighbour at its old position and
// hide another at its new position. Mark both endpoints in one point mask.
std::vector<bool> changedOwners(const world::MatterSnapshot& next, const Coverage* previous,
                                std::stop_token cancellation) {
    const auto& current = next.fields->extents;
    if (!previous) {
        return std::vector<bool>(current.size(), true);
    }
    const auto& before = *previous->source.matter;
    const auto& old = before.fields->extents;
    std::vector<bool> changed(std::max(old.size(), current.size()));
    std::vector<std::uint32_t> moved;
    for (std::uint32_t point = 0; point < changed.size(); ++point) {
        if (point >= old.size() || point >= current.size() ||
            old[point].cornersMeters != current[point].cornersMeters) {
            changed[point] = true;
            moved.push_back(point);
        }
    }
    for (const auto point : moved) {
        if (moved.size() == changed.size() || cancellation.stop_requested()) {
            break;
        }
        for (const auto* snapshot : {&before, &next}) {
            const auto& volumes = snapshot->fields->extents;
            if (point >= volumes.size()) {
                continue;
            }
            const auto bounds = world::volumeBounds(volumes[point]);
            for (auto other : world::closedCandidates(*snapshot, bounds)) {
                if (world::boxesOverlap(bounds, world::volumeBounds(volumes[other]), true)) {
                    changed[other] = true;
                }
            }
        }
    }
    return changed;
}
} // namespace

std::expected<Coverage, std::string> buildCoverage(const voxelStream::Source& source, const Coverage* previous,
                                                   std::stop_token cancellation) try {
    if (!source.matter || !source.matter->fields || !source.material ||
        source.revision.revision != source.matter->fields->revision ||
        !source.material->belongsTo(source.matter->fields)) {
        return std::unexpected("Terrain requires the matching committed matter, revision and material");
    }
    if (source.matter->fields->extents.size() > maximumSourcePoints) {
        return std::unexpected("Terrain source point budget exceeded");
    }
    if (cancellation.stop_requested()) {
        return std::unexpected("Terrain coverage cancelled");
    }
    if (previous && source == previous->source) {
        auto result = *previous;
        result.reusedRegionCount = result.regions.size();
        return result;
    }
    if (previous && (source.revision.runIdentity != previous->source.revision.runIdentity ||
                     source.revision.revision <= previous->source.revision.revision)) {
        previous = nullptr;
    }
    const auto changed = changedOwners(*source.matter, previous, cancellation);
    auto exposed = exterior(*source.matter, changed, cancellation);
    if (!exposed) {
        return std::unexpected(exposed.error());
    }
    std::map<RegionIdentifier, std::pair<RegionHandle, std::vector<Triangle>>> groups;
    for (const auto& triangle : *exposed) {
        const auto key = identifyRegion(source.matter->fields->extents[triangle.point]);
        if (!key) {
            return std::unexpected(key.error());
        }
        groups[*key].second.push_back(triangle);
    }
    if (previous) {
        const auto retain = [&](const Triangle& triangle) {
            return !changed[triangle.point];
        };
        for (const auto& region : previous->regions) {
            auto& [original, triangles] = groups[region->identifier];
            original = region;
            if (triangles.empty() && std::ranges::all_of(region->triangles, retain)) {
                continue;
            }
            std::ranges::copy_if(region->triangles, std::back_inserter(triangles), retain);
            if (triangles.empty()) {
                groups.erase(region->identifier);
            }
        }
    }
    Coverage result{source, {}};
    result.regions.reserve(groups.size());
    result.storageBytes = sizeof(Coverage) + result.regions.capacity() * sizeof(RegionHandle);
    for (auto& [identifier, group] : groups) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Terrain coverage cancelled");
        }
        auto& [original, triangles] = group;
        // Keep the same point and fragment order as a cold build.
        std::ranges::stable_sort(triangles, {}, &Triangle::point);
        auto region = buildRegion(source, identifier, std::move(triangles), previous, original);
        result.triangleCount += region->triangles.size();
        if (result.triangleCount > maximumBoundaryTriangles) {
            return std::unexpected("Terrain coverage triangle budget exceeded");
        }
        result.storageBytes += sizeof(Region) + region->triangles.capacity() * sizeof(Triangle);
        result.reusedRegionCount += region == original;
        result.regions.push_back(std::move(region));
    }
    return result;
} catch (const std::bad_alloc&) {
    return std::unexpected("Terrain allocation failed");
} catch (const std::length_error&) {
    return std::unexpected("Terrain storage capacity exceeded");
}
} // namespace derivean::engine::terrainDetail
