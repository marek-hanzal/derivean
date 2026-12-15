#include "terrain-revision/fn/BuildRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include <algorithm>
#include <cmath>
#include <numeric>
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
} // namespace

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

std::shared_ptr<const Region> buildRegion(const voxelStream::Source& source, RegionIdentifier identifier,
                                          std::vector<Triangle> triangles, const Coverage* previous,
                                          const std::shared_ptr<const Region>& original) {
    // No triangles supplied for an existing region means its whole geometry was retained by the plan.
    const auto current = source.revision.revision;
    RegionRevision revision{current, current, current};
    if (original && (triangles.empty() || std::ranges::equal(triangles, original->triangles, std::ranges::equal_to{},
                                                             &Triangle::point, &Triangle::point))) {
        revision = appearanceRevision(source, previous->source, *original);
        if (!triangles.empty() && triangles != original->triangles) {
            revision.geometry = current;
        }
        if (revision == original->revision) {
            return original;
        }
        if (revision.geometry == original->revision.geometry) {
            auto region = std::make_shared<Region>(*original);
            region->revision = revision;
            return region;
        }
    }
    // A changed point binding also changes the addresses of both optical columns.
    return std::make_shared<const Region>(
        Region{identifier, revision, regionOrigin(identifier), triangleBounds(triangles), std::move(triangles)});
}
} // namespace derivean::engine::terrainDetail
