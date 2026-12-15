#include "terrain-detail/fn/SelectDetail.hpp"
#include "flight-clearance/fn/FlightClearance.hpp"
#include "flight-clearance/fn/MatterClearance.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "terrain-selection/fn/SurfaceRequests.hpp"
#include "terrain-selection/fn/Visibility.hpp"
#include "voxel-grid/constant/VoxelScale.hpp"
#include "voxel-grid/fn/VoxelGrid.hpp"
#include "voxel-stream/fn/RegionCoordinates.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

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
    std::optional<world::Vector3Double> focus, std::span<const voxelStream::RegionCoordinate> previous,
    world::Vector3Double eye, const world::MatterSnapshot& matter) {
    constexpr double side = 3 * regionSideMeters;
    std::optional<world::Vector3Double> previousLower;
    if (previous.size() == 27) {
        if (const auto box = voxelStream::regionBox(std::ranges::min(previous))) {
            previousLower = voxelGrid::voxelCornerMeters(box->lower);
        }
    }
    const auto lowerCorner = [&](world::Vector3Double point) {
        // Keep the 3³ window within a quarter region past a seam (docs/terrain-detail.md).
        if (previousLower && std::ranges::all_of(world::coordinateAxes, [&](auto axis) {
                return std::abs(point.*axis - ((*previousLower).*axis + side / 2)) <= 0.75 * regionSideMeters;
            })) {
            return *previousLower;
        }
        for (auto axis : world::coordinateAxes) {
            point.*axis = (std::floor(point.*axis / regionSideMeters) - 1) * regionSideMeters;
        }
        return point;
    };
    auto lower = focus.transform(lowerCorner);
    const auto inWindow = [&](auto axis) {
        const double offset = eye.*axis - (*lower).*axis;
        constexpr double radius = flightClearance::nativeEyeRadiusMeters + flightClearance::windowReserveMeters;
        return offset >= radius && offset + radius < side;
    };
    const bool coversEye = lower && std::ranges::all_of(world::coordinateAxes, inWindow);
    // The nearest visible patch can omit an unseen voxel touching the eye. Resolve only that uncertainty.
    if (!coversEye && flightClearance::matterClearance(matter, eye, eye, flightClearance::eyeRadiusMeters,
                                                       flightClearance::windowReserveMeters) ==
                          voxelCollision::CollisionStatus::unavailable) {
        focus = eye;
        lower = lowerCorner(eye);
    }
    if (!lower) {
        return std::vector<voxelStream::RegionCoordinate>{};
    }
    if (lower == previousLower) {
        return std::vector(previous.begin(), previous.end());
    }
    return voxelStream::regionsCovering({*lower, world::addVectors(*lower, {side, side, side})}, *focus);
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
    std::optional<world::Vector3Double> focus;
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
    auto window = nativeWindow(focus, previousNativeRegions, view.eyeMeters, *coverage.source.matter);
    if (!window) {
        return std::unexpected(window.error());
    }
    result.nativeRegions = std::move(*window);
    return result;
}
} // namespace derivean::engine::terrainDetail
