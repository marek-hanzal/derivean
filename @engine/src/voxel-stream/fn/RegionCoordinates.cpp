#include "voxel-stream/fn/RegionCoordinates.hpp"
#include "voxel-grid/fn/VoxelBoxLayout.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/constant/RegionBudget.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::voxelStream {
namespace {
constexpr auto regionEdgeVoxels = voxelGrid::RegionEdgeVoxels;
constexpr std::int64_t minimumRegion = std::numeric_limits<std::int64_t>::min() / regionEdgeVoxels;
constexpr std::int64_t maximumRegion = std::numeric_limits<std::int64_t>::max() / regionEdgeVoxels - 1;
constexpr double regionEdgeMeters = static_cast<double>(regionEdgeVoxels) * voxelGrid::VoxelEdgeMeters;

std::int64_t regionIndex(std::int64_t voxel) {
    return voxel / regionEdgeVoxels - (voxel % regionEdgeVoxels < 0);
}

bool validRegionIndex(std::int64_t coordinate) {
    return coordinate >= minimumRegion && coordinate <= maximumRegion;
}

bool containsInterval(double lower, double upper) {
    return std::isfinite(lower) && std::isfinite(upper) && lower < upper;
}

double distanceSquared(RegionCoordinate region, world::Vector3Double focus) {
    const double differenceX = (static_cast<double>(region.coordinateX) + 0.5) * regionEdgeMeters - focus.coordinateX;
    const double differenceY = (static_cast<double>(region.coordinateY) + 0.5) * regionEdgeMeters - focus.coordinateY;
    const double differenceZ = (static_cast<double>(region.coordinateZ) + 0.5) * regionEdgeMeters - focus.coordinateZ;
    return differenceX * differenceX + differenceY * differenceY + differenceZ * differenceZ;
}
} // namespace

std::optional<RegionCoordinate> regionContaining(world::Vector3Double positionMeters) {
    const auto voxel = voxelGrid::voxelIndexAt(positionMeters);
    if (!voxel) {
        return std::nullopt;
    }
    const RegionCoordinate region{regionIndex(voxel->coordinateX), regionIndex(voxel->coordinateY),
                                  regionIndex(voxel->coordinateZ)};
    return regionBox(region) ? std::optional{region} : std::nullopt;
}

std::optional<voxelGrid::VoxelBox> regionBox(RegionCoordinate region) {
    if (!validRegionIndex(region.coordinateX) || !validRegionIndex(region.coordinateY) ||
        !validRegionIndex(region.coordinateZ)) {
        return std::nullopt;
    }
    const voxelGrid::VoxelIndex lower{region.coordinateX * regionEdgeVoxels, region.coordinateY * regionEdgeVoxels,
                                      region.coordinateZ * regionEdgeVoxels};
    const voxelGrid::VoxelBox box{lower,
                                  {lower.coordinateX + regionEdgeVoxels, lower.coordinateY + regionEdgeVoxels,
                                   lower.coordinateZ + regionEdgeVoxels}};
    return voxelGrid::validGeometryBox(box) ? std::optional{box} : std::nullopt;
}

std::expected<std::vector<RegionCoordinate>, std::string> regionsCovering(world::SpaceBox bounds,
                                                                          world::Vector3Double focusMeters) {
    const auto [lowerMeters, upperMeters] = bounds;
    if (!containsInterval(lowerMeters.coordinateX, upperMeters.coordinateX) ||
        !containsInterval(lowerMeters.coordinateY, upperMeters.coordinateY) ||
        !containsInterval(lowerMeters.coordinateZ, upperMeters.coordinateZ) || !regionContaining(focusMeters)) {
        return std::unexpected("Invalid local terrain view bounds");
    }
    const auto lower = regionContaining(lowerMeters);
    const auto last = regionContaining({std::nextafter(upperMeters.coordinateX, lowerMeters.coordinateX),
                                        std::nextafter(upperMeters.coordinateY, lowerMeters.coordinateY),
                                        std::nextafter(upperMeters.coordinateZ, lowerMeters.coordinateZ)});
    if (!lower || !last) {
        return std::unexpected("Local terrain view bounds exceed coordinate range");
    }
    const auto countX = last->coordinateX - lower->coordinateX + 1;
    const auto countY = last->coordinateY - lower->coordinateY + 1;
    const auto countZ = last->coordinateZ - lower->coordinateZ + 1;
    constexpr auto budget = static_cast<std::int64_t>(maximumRequestedRegions);
    if (countX > budget || countY > budget / countX || countZ > budget / (countX * countY)) {
        return std::unexpected("Local terrain view exceeds region budget");
    }
    std::vector<RegionCoordinate> regions;
    regions.reserve(static_cast<std::size_t>(countX * countY * countZ));
    for (auto coordinateX = lower->coordinateX; coordinateX <= last->coordinateX; ++coordinateX) {
        for (auto coordinateY = lower->coordinateY; coordinateY <= last->coordinateY; ++coordinateY) {
            for (auto coordinateZ = lower->coordinateZ; coordinateZ <= last->coordinateZ; ++coordinateZ) {
                regions.push_back({coordinateX, coordinateY, coordinateZ});
            }
        }
    }
    std::ranges::sort(regions, [focusMeters](RegionCoordinate first, RegionCoordinate second) {
        const double firstDistance = distanceSquared(first, focusMeters);
        const double secondDistance = distanceSquared(second, focusMeters);
        return firstDistance == secondDistance ? first < second : firstDistance < secondDistance;
    });
    return regions;
}
} // namespace derivean::engine::voxelStream
