#include "terrain-detail/fn/SelectDetail.hpp"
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
    auto center = voxelStream::regionContaining(focus);
    if (!center) {
        return std::unexpected("Visible detail outside the native grid");
    }
    // A one-quarter cell dead band stops a moving footprint from alternating requests along a seam.
    if (previous.size() == 27) {
        auto lower = previous.front();
        for (const auto& region : previous) {
            lower.coordinateX = std::min(lower.coordinateX, region.coordinateX);
            lower.coordinateY = std::min(lower.coordinateY, region.coordinateY);
            lower.coordinateZ = std::min(lower.coordinateZ, region.coordinateZ);
        }
        const auto keep = [](std::int64_t current, std::int64_t priorLower, double coordinate) {
            return std::abs(coordinate / regionSideMeters - (static_cast<double>(priorLower) + 1.5)) <= 0.75
                       ? priorLower + 1
                       : current;
        };
        center->coordinateX = keep(center->coordinateX, lower.coordinateX, focus.coordinateX);
        center->coordinateY = keep(center->coordinateY, lower.coordinateY, focus.coordinateY);
        center->coordinateZ = keep(center->coordinateZ, lower.coordinateZ, focus.coordinateZ);
    }
    const world::Vector3Double anchor{static_cast<double>(center->coordinateX),
                                      static_cast<double>(center->coordinateY),
                                      static_cast<double>(center->coordinateZ)};
    const auto lower = world::scaleVector(world::subtractVectors(anchor, {1, 1, 1}), regionSideMeters);
    const auto upper = world::scaleVector(world::addVectors(anchor, {2, 2, 2}), regionSideMeters);
    return voxelStream::regionsCovering({lower, upper}, focus);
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
    result.focalLengthPixels = projection->focalLengthPixels;
    const auto target = world::scaleVector(view.forward, regionSideMeters);
    double closest = std::numeric_limits<double>::infinity();
    world::Vector3Double focus;
    for (std::size_t index = 0; index < coverage.regions.size(); ++index) {
        const auto& region = coverage.regions[index];
        if (!region) {
            return std::unexpected("Incomplete terrain coverage");
        }
        if (!visible(*projection, region->bounds)) {
            continue;
        }
        result.visibleRegions.push_back(index);
        for (const auto& triangle : region->triangles) {
            const auto polygon = detailPolygon(*projection, triangle, previousNativeRegions.empty() ? 1.0 : 0.75);
            if (polygon.empty()) {
                continue;
            }
            // The local window has a retention band. Its presence must not expand the entire display
            // footprint on a second selection of the same view.
            if (previousNativeRegions.empty()) {
                requestSurfaceTiles(result, *projection, polygon);
            } else {
                requestSurfaceTiles(result, *projection, detailPolygon(*projection, triangle, 1.0));
            }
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
