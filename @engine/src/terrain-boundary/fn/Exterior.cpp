#include "terrain-boundary/fn/Exterior.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "matter-contact/fn/ContactPolygon.hpp"
#include "matter-section/fn/ExactPlaneGeometry.hpp"
#include "spatial-index/fn/SpatialIndex.hpp"
#include "terrain-boundary/schema/SourceFace.hpp"
#include "terrain-detail/constant/CoverageBudget.hpp"
#include <algorithm>
#include <cmath>
#include <optional>
#include <tuple>

namespace derivean::engine::terrainDetail {
namespace {
using Corners = std::array<world::Vector3Double, 3>;

auto coordinates(world::Vector3Double position) {
    return std::tuple{position.coordinateX, position.coordinateY, position.coordinateZ};
}

bool faceOrder(const SourceFace& first, const SourceFace& second) {
    return std::ranges::lexicographical_compare(first.corners, second.corners, std::ranges::less{}, coordinates,
                                                coordinates);
}

int side(const Corners& corners, world::Vector3Double position) {
    if (std::ranges::contains(corners, position)) {
        return 0;
    }
    return world::orientationSign({corners[0], corners[1]}, {corners[0], corners[2]}, {corners[0], position});
}

// A face may be tiled by several volumes. Only an exact contact on the outside
// can hide area. No distance tolerance, including at a one-spacing gap.
std::optional<Corners> contact(const Corners& corners, const world::MaterialVolume& other) {
    Corners cover;
    std::size_t count = 0;
    for (const auto vertex : other.cornersMeters) {
        const auto sign = side(corners, vertex);
        if (sign < 0) {
            return std::nullopt;
        }
        if (sign == 0) {
            cover[count++] = vertex;
        }
    }
    return count == cover.size() ? std::optional{cover} : std::nullopt;
}

world::ContactTriangle exact(const Corners& corners) {
    return {world::exactPlanePosition(corners[0]), world::exactPlanePosition(corners[1]),
            world::exactPlanePosition(corners[2])};
}

bool canOverlapInArea(world::SpaceBox first, world::SpaceBox second) {
    unsigned positiveAxes = 0;
    for (auto axis : world::coordinateAxes) {
        const auto lower = std::max(first.lowerMeters.*axis, second.lowerMeters.*axis);
        const auto upper = std::min(first.upperMeters.*axis, second.upperMeters.*axis);
        if (lower > upper) {
            return false;
        }
        positiveAxes += lower < upper;
    }
    return positiveAxes >= 2;
}

std::expected<void, std::string> appendExterior(std::vector<Triangle>& triangles, const world::MatterSnapshot& matter,
                                                SourceFace face, std::stop_token cancellation) {
    auto& corners = face.corners;
    const auto& volumes = matter.fields->extents;
    if (side(corners, volumes[face.point].cornersMeters[face.opposite]) > 0) {
        std::swap(corners[1], corners[2]);
    }
    const auto bounds = world::volumeBounds({{corners[0], corners[1], corners[2], corners[0]}});
    std::vector<world::ContactPolygon> pieces;
    for (const auto point : world::closedCandidates(matter, bounds)) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Terrain coverage cancelled");
        }
        if (point == face.point || !canOverlapInArea(bounds, world::volumeBounds(volumes[point]))) {
            continue;
        }
        const auto cover = contact(corners, volumes[point]);
        if (!cover) {
            continue;
        }
        // An unchanged owner outside the rebuild can cancel a whole face too.
        if (std::ranges::is_permutation(corners, *cover)) {
            return {};
        }
        if (pieces.empty()) {
            const auto original = exact(corners);
            pieces.emplace_back(original.begin(), original.end());
        }
        const auto cutter = exact(*cover);
        std::vector<world::ContactPolygon> remainder;
        for (const auto& piece : pieces) {
            world::subtractContactPolygon(piece, cutter, remainder);
            if (remainder.size() > maximumBoundaryTriangles || cancellation.stop_requested()) {
                return std::unexpected("Terrain contact subdivision cancelled or exhausted");
            }
        }
        if (remainder.empty()) {
            return {};
        }
        pieces = std::move(remainder);
    }
    const auto area = world::orientedAreaVector(world::subtractVectors(corners[1], corners[0]),
                                                world::subtractVectors(corners[2], corners[0]));
    const double length = std::hypot(area.coordinateX, area.coordinateY, area.coordinateZ);
    if (!(length > 0) || !std::isfinite(length)) {
        return std::unexpected("Unrepresentable terrain normal");
    }
    const auto outward = world::scaleVector(area, 1.0 / length);
    if (pieces.empty()) {
        triangles.push_back({corners, outward, face.point});
    }
    for (const auto& polygon : pieces) {
        const auto first = world::roundExactPosition(polygon.front());
        auto second = world::roundExactPosition(polygon[1]);
        for (std::size_t index = 2; index < polygon.size(); ++index) {
            const auto third = world::roundExactPosition(polygon[index]);
            const auto fragment =
                world::orientedAreaVector(world::subtractVectors(second, first), world::subtractVectors(third, first));
            if (world::computeDotProduct(fragment, outward) > 0) {
                if (triangles.size() >= maximumBoundaryTriangles) {
                    return std::unexpected("Terrain boundary triangle budget exceeded");
                }
                triangles.push_back({{first, second, third}, outward, face.point});
            }
            second = third;
        }
    }
    return {};
}
} // namespace

std::expected<std::vector<Triangle>, std::string> exterior(const world::MatterSnapshot& matter,
                                                           const std::vector<bool>& changed,
                                                           std::stop_token cancellation) {
    if (cancellation.stop_requested()) {
        return std::unexpected("Terrain coverage cancelled");
    }
    std::vector<SourceFace> faces;
    faces.reserve(std::ranges::count(changed, true) * 4);
    for (std::uint32_t point = 0; point < matter.fields->extents.size(); ++point) {
        if (!changed[point]) {
            continue;
        }
        const auto& vertices = matter.fields->extents[point].cornersMeters;
        for (unsigned opposite = 0; opposite < vertices.size(); ++opposite) {
            Corners corners{vertices[(opposite + 1) % 4], vertices[(opposite + 2) % 4], vertices[(opposite + 3) % 4]};
            std::ranges::sort(corners, {}, coordinates);
            faces.push_back({corners, point, opposite});
        }
    }
    // Disjoint S01 interiors allow exactly two owners of a matching triangle.
    std::ranges::sort(faces, faceOrder);
    std::vector<Triangle> triangles;
    for (std::size_t index = 0; index < faces.size(); ++index) {
        if (cancellation.stop_requested()) {
            return std::unexpected("Terrain coverage cancelled");
        }
        if (index + 1 < faces.size() && faces[index].corners == faces[index + 1].corners) {
            ++index;
            continue;
        }
        if (triangles.size() >= maximumBoundaryTriangles) {
            return std::unexpected("Terrain boundary triangle budget exceeded");
        }
        if (auto result = appendExterior(triangles, matter, faces[index], cancellation); !result) {
            return std::unexpected(result.error());
        }
    }
    return triangles;
}
} // namespace derivean::engine::terrainDetail
