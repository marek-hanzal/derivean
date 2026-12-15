#include "voxel-render/fn/ClipFlightRegion.hpp"
#include "material-geometry/fn/BoxBounds.hpp"
#include "terrain-detail/schema/Region.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <limits>

namespace derivean::render {
namespace {
using world::Vector3Double;
using Polygon = std::array<Vector3Double, maximumClippedTriangles + 2>;

Vector3Double intersection(Vector3Double first, Vector3Double second, double firstDistance, double secondDistance) {
    // Always interpolate from inside. Adjacent triangles traverse the common edge in opposite directions.
    if (firstDistance < 0) {
        std::swap(first, second);
        std::swap(firstDistance, secondDistance);
    }
    const double fraction = firstDistance / (firstDistance - secondDistance);
    Vector3Double result;
    for (auto axis : world::coordinateAxes) {
        result.*axis = std::lerp(first.*axis, second.*axis, fraction);
    }
    return result;
}

// Sutherland and Hodgman, Fig. 2 and Fig. 4 (docs/credits.md). Keep a narrow guard band so
// the GPU still applies its own exact clip boundaries after narrowing the final coordinates.
void clip(Polygon& polygon, Polygon& next, std::size_t& count, Vector3Double normal, double offset) {
    if (!count) {
        return;
    }
    std::size_t size = 0;
    auto previous = polygon[count - 1];
    double prior = world::computeDotProduct(previous, normal) + offset;
    for (std::size_t index = 0; index < count; ++index) {
        const auto current = polygon[index];
        const double distance = world::computeDotProduct(current, normal) + offset;
        if ((prior > 0 && distance < 0) || (prior < 0 && distance > 0)) {
            next.at(size++) = intersection(previous, current, prior, distance);
        }
        if (distance >= 0) {
            next.at(size++) = current;
        }
        previous = current;
        prior = distance;
    }
    std::copy_n(next.begin(), size, polygon.begin());
    count = size;
}

std::array<float, 3> narrow(Vector3Double point) {
    return {static_cast<float>(point.coordinateX), static_cast<float>(point.coordinateY),
            static_cast<float>(point.coordinateZ)};
}
} // namespace

bool requiresEyeCoordinates(const engine::camera::FlightView& view, const engine::terrainDetail::Region& region) {
    const auto relative = world::relativeBox(region.bounds, region.originMeters);
    double span = 0;
    Vector3Double closest;
    for (auto axis : world::coordinateAxes) {
        span = std::max({span, std::abs(relative.lowerMeters.*axis), std::abs(relative.upperMeters.*axis)});
        closest.*axis =
            std::clamp(view.eyeMeters.*axis, region.bounds.lowerMeters.*axis, region.bounds.upperMeters.*axis);
    }
    const auto distance = world::computeVectorLength(world::subtractVectors(closest, view.eyeMeters));
    const auto tangent = view.tangentHalfVertical;
    const auto corner = std::hypot(1., tangent, tangent * view.viewport.widthPixels / view.viewport.heightPixels);
    const auto minimumDepth = std::max(view.nearMeters, distance / corner);
    const auto focal = view.viewport.heightPixels / (2 * tangent);
    // Estimate cancellation between two regional binary32 operands before projection.
    const auto errorPixels = 4 * std::numeric_limits<float>::epsilon() * span * focal * corner / minimumDepth;
    return errorPixels > 0.125;
}

std::vector<FlightTriangle> clipFlightRegion(const engine::camera::FlightView& view, const FlightRegion& region) {
    const double vertical = view.tangentHalfVertical;
    const double horizontal = vertical * view.viewport.widthPixels / view.viewport.heightPixels;
    const auto guard = 1 + 16 * std::numeric_limits<float>::epsilon();
    std::vector<FlightTriangle> clipped;
    Polygon polygon;
    Polygon next;
    for (std::size_t index = 0; index < region.source->triangles.size(); ++index) {
        auto& source = region.source->triangles[index];
        std::size_t count = 3;
        for (std::size_t corner = 0; corner < 3; ++corner) {
            polygon[corner] = world::subtractVectors(source.cornersMeters[corner], view.eyeMeters);
        }
        clip(polygon, next, count, view.forward, -view.nearMeters / guard);
        clip(polygon, next, count, world::scaleVector(view.forward, -1), view.farMeters * guard);
        for (double sign : {-1., 1.}) {
            clip(polygon, next, count,
                 world::addVectors(world::scaleVector(view.forward, horizontal * guard),
                                   world::scaleVector(view.right, sign)),
                 0);
            clip(polygon, next, count,
                 world::addVectors(world::scaleVector(view.forward, vertical * guard),
                                   world::scaleVector(view.up, sign)),
                 0);
        }
        for (std::size_t corner = 2; corner < count; ++corner) {
            auto& triangle = clipped.emplace_back(region.triangles[index]);
            triangle.cornersMeters = {narrow(polygon[0]), narrow(polygon[corner - 1]), narrow(polygon[corner])};
        }
    }
    return clipped;
}
} // namespace derivean::render
