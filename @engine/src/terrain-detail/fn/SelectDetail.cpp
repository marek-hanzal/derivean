#include "terrain-detail/fn/SelectDetail.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-selection/fn/SurfaceRequests.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::engine::terrainDetail {
namespace {
constexpr double regionSideMeters = voxelGrid::RegionEdgeVoxels * voxelGrid::VoxelEdgeMeters;

// The nearest point of a clipped convex patch is on an edge, or the perpendicular foot in the interior.
world::Vector3Double nearest(std::span<const world::Vector3Double> polygon, world::Vector3Double normal,
                             world::Vector3Double target) {
    const auto foot = world::addVectors(
        target,
        world::scaleVector(normal, world::computeDotProduct(normal, world::subtractVectors(polygon.front(), target))));
    bool interior = polygon.size() >= 3;
    auto best = polygon.front();
    double minimum = std::numeric_limits<double>::infinity();
    auto previous = polygon.back();
    for (const auto current : polygon) {
        const auto edge = world::subtractVectors(current, previous);
        const auto toward = world::subtractVectors(target, previous);
        interior &= world::computeDotProduct(world::computeCrossProduct(edge, toward), normal) >= 0;
        const double squared = world::computeVectorLengthSquared(edge);
        const auto fraction = squared > 0 ? std::clamp(world::computeDotProduct(edge, toward) / squared, 0., 1.) : 0.;
        const auto candidate = world::addVectors(previous, world::scaleVector(edge, fraction));
        const double distance = world::computeVectorLengthSquared(world::subtractVectors(candidate, target));
        if (distance < minimum) {
            minimum = distance;
            best = candidate;
        }
        previous = current;
    }
    return interior ? foot : best;
}

std::expected<std::vector<voxelStream::RegionCoordinate>, std::string> nativeWindow(
    world::Vector3Double focus, std::span<const voxelStream::RegionCoordinate> previous) {
    // A 3³ window contains its lexicographically smallest corner. Keep that window while the
    // target oscillates by less than a quarter region past a seam (docs/terrain-detail.md).
    if (previous.size() == 27) {
        const auto lower = std::ranges::min(previous);
        const auto near = [](double position, std::int64_t start) {
            return std::abs(position / regionSideMeters - (static_cast<double>(start) + 1.5)) <= 0.75;
        };
        if (near(focus.coordinateX, lower.coordinateX) && near(focus.coordinateY, lower.coordinateY) &&
            near(focus.coordinateZ, lower.coordinateZ)) {
            return std::vector(previous.begin(), previous.end());
        }
    }
    const auto start = [](double coordinate) {
        return (std::floor(coordinate / regionSideMeters) - 1) * regionSideMeters;
    };
    const world::Vector3Double lower{start(focus.coordinateX), start(focus.coordinateY), start(focus.coordinateZ)};
    constexpr double side = 3 * regionSideMeters;
    return voxelStream::regionsCovering({lower, world::addVectors(lower, {side, side, side})}, focus);
}
} // namespace

std::expected<Selection, std::string> selectDetail(
    const Coverage& coverage, const camera::FlightView& view,
    std::span<const voxelStream::RegionCoordinate> previousNativeRegions) {
    if (!coverage.source.matter || !coverage.source.material || !coverage.source.matter->fields ||
        coverage.source.revision != view.revision ||
        coverage.source.matter->fields->revision != view.revision.revision ||
        !coverage.source.material->belongsTo(coverage.source.matter->fields)) {
        return std::unexpected("Flight selection requires the presented revision and matching matter and material");
    }
    const auto projection = visibility(view);
    if (!projection) {
        return std::unexpected(projection.error());
    }
    Selection result;
    auto detailPlanes = projection->planes;
    detailPlanes.back() = projection->detailLimit;
    const auto target = world::scaleVector(view.forward, regionSideMeters);
    double closest = std::numeric_limits<double>::infinity();
    world::Vector3Double focus;
    for (std::size_t index = 0; index < coverage.regions.size(); ++index) {
        const auto& region = coverage.regions[index];
        if (!region) {
            return std::unexpected("Incomplete terrain coverage");
        }
        const auto bounds = world::relativeBox(region->bounds, view.eyeMeters);
        if (std::ranges::any_of(projection->planes, [&](const auto& plane) {
                return outside(plane, bounds);
            })) {
            continue;
        }
        result.visibleRegions.push_back(index);
        if (outside(projection->detailLimit, bounds)) {
            continue;
        }
        for (const auto& triangle : region->triangles) {
            const auto& corners = triangle.cornersMeters;
            std::vector<world::Vector3Double> polygon(corners.begin(), corners.end());
            for (auto& vertex : polygon) {
                vertex = world::subtractVectors(vertex, view.eyeMeters);
            }
            polygon = clipForSelection(std::move(polygon), detailPlanes);
            if (polygon.empty()) {
                continue;
            }
            requestSurfaceTiles(result, *projection, polygon);
            const auto candidate = nearest(polygon, triangle.outward, target);
            const auto distance = world::computeVectorLengthSquared(world::subtractVectors(candidate, target));
            if (distance < closest) {
                closest = distance;
                focus = world::addVectors(view.eyeMeters, candidate);
            }
        }
    }
    prioritizeTiles(result, view.eyeMeters);
    if (std::isfinite(closest)) {
        auto window = nativeWindow(focus, previousNativeRegions);
        if (!window) {
            return std::unexpected(window.error());
        }
        result.nativeRegions = std::move(*window);
    }
    return result;
}
} // namespace derivean::engine::terrainDetail
