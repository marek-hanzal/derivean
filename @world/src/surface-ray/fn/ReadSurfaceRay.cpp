#include "material-geometry/fn/ExactVector.hpp"
#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/RoundRational.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include "surface-height/fn/SurfaceHeight.hpp"
#include "surface-height/schema/SurfaceCrossing.hpp"
#include "surface-height/schema/SurfaceRayReading.hpp"
#include "surface-ray/fn/ReadSurfaceTraceRay.hpp"
#include "surface-ray/fn/TraceSurfaceCrossing.hpp"
#include "surface-ray/schema/RayLimit.hpp"
#include "surface-ray/schema/SurfaceTraceRayReading.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <limits>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace derivean::world {
namespace {
using Interval = std::pair<RayLimit, RayLimit>;

bool earlier(const RayLimit& first, const RayLimit& second) {
    return first.numerator * second.denominator < second.numerator * first.denominator;
}

// Enclose each subtraction and division separately. Only reject a box when disjointness is certain.
bool reachesBounds(SpaceBox bounds, Vector3Double origin, Vector3Double direction) {
    constexpr double infinity = std::numeric_limits<double>::infinity();
    double near = 0, far = infinity;
    for (auto component : {&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ}) {
        const double step = direction.*component;
        const double start = origin.*component;
        double lower = bounds.lowerMeters.*component;
        double upper = bounds.upperMeters.*component;
        if (step == 0) {
            if (start < lower || start > upper) {
                return false;
            }
            continue;
        }
        if (step < 0) {
            std::swap(lower, upper);
        }
        const double outward = std::copysign(infinity, step);
        near = std::max(near, std::nextafter(std::nextafter(lower - start, -outward) / step, -infinity));
        far = std::min(far, std::nextafter(std::nextafter(upper - start, outward) / step, infinity));
        if (near > far) {
            return false;
        }
    }
    return true;
}

std::optional<Interval> clipLine(const MaterialVolume& volume, std::uint32_t point, Vector3Double origin,
                                 Vector3Double direction) {
    const auto& corners = volume.cornersMeters;
    // A fan of tetrahedra can share an apex on the ray. Three vertices strictly on one side of
    // a plane through the line, with the fourth on that plane, give at most isolated contact.
    constexpr std::array<Vector3Double, 3> axes{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}};
    for (const auto& axis : axes) {
        if (computeCrossProduct(axis, direction) == Vector3Double{}) {
            continue;
        }
        int sideSum = 0;
        for (const auto& corner : corners) {
            sideSum += orientationSign({Vector3Double{}, direction}, {Vector3Double{}, axis}, {origin, corner});
        }
        if (std::abs(sideSum) >= 3) {
            return std::nullopt;
        }
    }
    const int exponent = commonExponent({corners[0], corners[1], corners[2], corners[3], origin, direction});
    const auto travel = relativePosition(direction, {}, exponent);
    std::optional<RayLimit> entry, exit;
    for (std::size_t start = 0; start < corners.size(); ++start) {
        const auto anchor = corners[start];
        const auto edge = [&](std::size_t offset) {
            return relativePosition(corners[(start + offset) % 4], anchor, exponent);
        };
        const auto normal = exactNormal(edge(1), edge(2));
        const int inward = projection(normal, edge(3)).sign();
        Integer offset = projection(normal, relativePosition(origin, anchor, exponent)) * inward;
        Integer slope = projection(normal, travel) * inward;
        // The entire line can lie on a face. Apply the same symbolic displacement as containsPosition.
        if (slope == 0) {
            if (offset < 0 || (offset == 0 && inward * contactSign(normal) < 0)) {
                return std::nullopt;
            }
            continue;
        }
        // Inside iff offset + parameter * slope >= 0. Keep negative entries until shared faces cancel.
        if (slope > 0) {
            RayLimit limit{-offset, std::move(slope), point};
            if (!entry || earlier(*entry, limit)) {
                entry = std::move(limit);
            }
        } else {
            RayLimit limit{std::move(offset), -slope, point};
            if (!exit || earlier(limit, *exit)) {
                exit = std::move(limit);
            }
        }
        if (exit && (exit->numerator < 0 || (entry && !earlier(*entry, *exit)))) {
            return std::nullopt;
        }
    }
    // A nonzero line through a bounded, nondegenerate tetrahedron has both bounds.
    return Interval{std::move(*entry), std::move(*exit)};
}

std::expected<SurfaceCrossing, std::string> measureCrossing(const RayLimit& limit, bool entering, Vector3Double origin,
                                                            Vector3Double direction) {
    // Round only the final coordinates, even when a distant origin cancels most of the displacement.
    constexpr int digits = std::numeric_limits<double>::digits;
    const int exponent = std::min(commonExponent({origin, direction}), digits);
    const auto start = relativePosition(origin, {}, exponent);
    const auto travel = relativePosition(direction, {}, exponent);
    const Integer denominator = limit.denominator * powerOfTwo(digits - exponent);
    constexpr std::array components{&Vector3Double::coordinateX, &Vector3Double::coordinateY,
                                    &Vector3Double::coordinateZ};
    Vector3Double displacement, position;
    for (std::size_t axis = 0; axis < components.size(); ++axis) {
        const Integer movement = travel[axis] * limit.numerator;
        const Integer coordinate = start[axis] * limit.denominator + movement;
        displacement.*components[axis] = roundRatioToBinary64(movement, denominator);
        position.*components[axis] = roundRatioToBinary64(coordinate, denominator);
    }
    const double distance = std::hypot(displacement.coordinateX, displacement.coordinateY, displacement.coordinateZ);
    if (!finitePosition(position) || !std::isfinite(distance) || (distance == 0 && limit.numerator != 0)) {
        return std::unexpected("unrepresentable surface crossing");
    }
    return SurfaceCrossing{position, distance, limit.point, entering};
}

template <typename Visit>
std::expected<void, std::string> visitCrossings(const MatterView& view, Vector3Double originMeters,
                                                Vector3Double direction, const Visit& visit) {
    if (!view || !view->fields || !finitePosition(originMeters) || !finitePosition(direction) ||
        direction == Vector3Double{}) {
        return std::unexpected("surface ray requires committed matter, a finite origin and a finite nonzero direction");
    }
    std::vector<Interval> intervals;
    const auto& volumes = view->fields->extents;
    for (std::uint32_t point = 0; point < volumes.size(); ++point) {
        const auto& volume = volumes[point];
        if (reachesBounds(volumeBounds(volume), originMeters, direction)) {
            if (auto interval = clipLine(volume, point, originMeters, direction)) {
                intervals.push_back(std::move(*interval));
            }
        }
    }
    std::ranges::sort(intervals, earlier, &Interval::first);
    for (std::size_t index = 0; index < intervals.size(); ++index) {
        const auto& entry = intervals[index].first;
        // S01 forbids overlapping interiors. Adjacent runs can only touch at the same exact parameter.
        while (index + 1 < intervals.size() && !earlier(intervals[index].second, intervals[index + 1].first)) {
            ++index;
        }
        if (entry.numerator >= 0) {
            if (auto result = visit(entry, true); !result) {
                return result;
            }
        }
        const auto& exit = intervals[index].second;
        if (auto result = visit(exit, false); !result) {
            return result;
        }
    }
    return {};
}
} // namespace

std::expected<SurfaceRayReading, std::string> readSurfaceRay(const MatterView& view, Vector3Double originMeters,
                                                             Vector3Double direction) {
    SurfaceRayReading reading;
    const auto visited = visitCrossings(view, originMeters, direction,
                                        [&](const RayLimit& limit, bool entering) -> std::expected<void, std::string> {
                                            auto crossing = measureCrossing(limit, entering, originMeters, direction);
                                            if (!crossing) {
                                                return std::unexpected(std::move(crossing.error()));
                                            }
                                            reading.crossings.push_back(*crossing);
                                            return {};
                                        });
    if (!visited) {
        return std::unexpected(visited.error());
    }
    reading.fields = view->fields;
    return reading;
}

std::expected<SurfaceTraceRayReading, std::string> readSurfaceTraceRay(const MatterView& view,
                                                                       Vector3Double originMeters,
                                                                       Vector3Double direction) {
    SurfaceTraceRayReading reading;
    const auto visited = visitCrossings(
        view, originMeters, direction, [&](const RayLimit& limit, bool entering) -> std::expected<void, std::string> {
            auto crossing = measureCrossing(limit, entering, originMeters, direction);
            if (!crossing) {
                return std::unexpected(std::move(crossing.error()));
            }
            auto trace = traceSurfaceCrossing(*view->fields, *crossing, limit, originMeters, direction);
            if (!trace) {
                return std::unexpected(std::move(trace.error()));
            }
            reading.crossings.push_back(std::move(*trace));
            return {};
        });
    if (!visited) {
        return std::unexpected(visited.error());
    }
    reading.fields = view->fields;
    return reading;
}
} // namespace derivean::world
