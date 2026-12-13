#include "material-geometry/fn/Orientation.hpp"
#include "material-geometry/fn/ScaledInteger.hpp"
#include "material-geometry/fn/VolumeGeometry.hpp"
#include <algorithm>
#include <limits>
#include <optional>
#include <span>
#include <type_traits>

namespace derivean::world {
namespace {
template <typename Scalar> using Position = std::array<Scalar, 3>;
template <typename Scalar> using Tetrahedron = std::array<Position<Scalar>, 4>;

template <typename Scalar> struct BoxPlane {
    std::size_t coordinate;
    Scalar limit;
    bool keepAbove;
};

template <typename Scalar> Scalar volumeOf(const Tetrahedron<Scalar>& volume) {
    Position<Scalar> first, second, third;
    for (std::size_t axis = 0; axis < 3; ++axis) {
        first[axis] = volume[1][axis] - volume[0][axis];
        second[axis] = volume[2][axis] - volume[0][axis];
        third[axis] = volume[3][axis] - volume[0][axis];
    }
    const Scalar determinant = first[0] * (second[1] * third[2] - second[2] * third[1]) +
                               first[1] * (second[2] * third[0] - second[0] * third[2]) +
                               first[2] * (second[0] * third[1] - second[1] * third[0]);
    using std::abs;
    return abs(determinant) / 6;
}

// Each cut leaves a smaller tetrahedron or a triangular prism, possibly degenerate.
// The same subdivision applies in either arithmetic (see docs/matter.md).
template <typename Scalar>
Scalar clippedVolume(const Tetrahedron<Scalar>& volume, std::span<const BoxPlane<Scalar>> planes) {
    if (planes.empty()) {
        return volumeOf(volume);
    }
    const auto& plane = planes.front();
    const auto remaining = planes.subspan(1);
    Tetrahedron<Scalar> sorted;
    std::size_t inside = 0;
    std::size_t outside = 4;
    for (const auto& corner : volume) {
        const auto& value = corner[plane.coordinate];
        if (plane.keepAbove ? value > plane.limit : value < plane.limit) {
            sorted[inside++] = corner;
        } else {
            sorted[--outside] = corner;
        }
    }
    if (inside == 0) {
        return 0;
    }
    if (inside == 4) {
        return clippedVolume(volume, remaining);
    }
    const auto cut = [&](std::size_t kept, std::size_t rejected) {
        const auto& start = sorted[kept];
        const auto& end = sorted[rejected];
        const auto axis = plane.coordinate;
        if (end[axis] == plane.limit) {
            return end;
        }
        const Scalar fraction = (plane.limit - start[axis]) / (end[axis] - start[axis]);
        Position<Scalar> intersection;
        for (std::size_t component = 0; component < 3; ++component) {
            intersection[component] = start[component] + fraction * (end[component] - start[component]);
        }
        intersection[axis] = plane.limit;
        return intersection;
    };
    if (inside == 1) {
        return clippedVolume<Scalar>({sorted[0], cut(0, 1), cut(0, 2), cut(0, 3)}, remaining);
    }
    const auto prism = [&](const Position<Scalar>& first, const Position<Scalar>& second, const Position<Scalar>& third,
                           const Position<Scalar>& firstEnd, const Position<Scalar>& secondEnd,
                           const Position<Scalar>& thirdEnd) -> Scalar {
        return clippedVolume<Scalar>({first, second, third, firstEnd}, remaining) +
               clippedVolume<Scalar>({second, third, firstEnd, secondEnd}, remaining) +
               clippedVolume<Scalar>({third, firstEnd, secondEnd, thirdEnd}, remaining);
    };
    if (inside == 2) {
        return prism(sorted[0], cut(0, 2), cut(0, 3), sorted[1], cut(1, 2), cut(1, 3));
    }
    return prism(sorted[0], sorted[1], sorted[2], cut(0, 3), cut(1, 3), cut(2, 3));
}

constexpr std::array coordinates{&Vector3Double::coordinateX, &Vector3Double::coordinateY, &Vector3Double::coordinateZ};

// Represent the input as its exact binary64 significand and a power of two.
// Build the scale directly, including for subnormals.
template <typename Scalar> Scalar coordinateValue(double value) {
    if constexpr (std::is_same_v<Scalar, double>) {
        return value;
    } else {
        if (value == 0) {
            return 0;
        }
        int exponent = 0;
        const double fraction = std::frexp(value, &exponent);
        constexpr int digits = std::numeric_limits<double>::digits;
        const auto significand = static_cast<std::int64_t>(std::ldexp(fraction, digits));
        const auto scale = powerOfTwo(std::abs(exponent - digits));
        if (exponent >= digits) {
            return Scalar(significand * scale);
        }
        return Scalar(significand, scale);
    }
}

template <typename Scalar> Scalar intersection(const MaterialVolume& volume, SpaceBox box, SpaceBox bounds) {
    Tetrahedron<Scalar> local;
    std::array<BoxPlane<Scalar>, 6> planes;
    std::size_t count = 0;
    for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
        const auto component = coordinates[axis];
        // Convert before subtraction. A distant corner can round two distinct
        // clipping planes to the same binary64 offset.
        const Scalar origin = coordinateValue<Scalar>(volume.cornersMeters.front().*component);
        for (std::size_t index = 0; index < local.size(); ++index) {
            local[index][axis] = coordinateValue<Scalar>(volume.cornersMeters[index].*component) - origin;
        }
        if (bounds.lowerMeters.*component < box.lowerMeters.*component) {
            planes[count++] = {axis, coordinateValue<Scalar>(box.lowerMeters.*component) - origin, true};
        }
        if (bounds.upperMeters.*component > box.upperMeters.*component) {
            planes[count++] = {axis, coordinateValue<Scalar>(box.upperMeters.*component) - origin, false};
        }
    }
    return clippedVolume<Scalar>(local, {planes.data(), count});
}

// Every maximum and minimum of a face inequality over the box occurs
// at a corner. Zero means tangency and contributes no volume.
std::optional<double> classifyBox(const MaterialVolume& volume, SpaceBox box) {
    const auto& corners = volume.cornersMeters;
    bool contained = true;
    for (std::size_t start = 0; start < 4; ++start) {
        const auto origin = corners[start];
        const DirectedSegment first{origin, corners[(start + 1) % 4]};
        const DirectedSegment second{origin, corners[(start + 2) % 4]};
        const int inward = orientationSign(first, second, {origin, corners[(start + 3) % 4]});
        bool enters = false;
        for (double horizontal : {box.lowerMeters.coordinateX, box.upperMeters.coordinateX}) {
            for (double vertical : {box.lowerMeters.coordinateY, box.upperMeters.coordinateY}) {
                for (double depth : {box.lowerMeters.coordinateZ, box.upperMeters.coordinateZ}) {
                    const int sign = orientationSign(first, second, {origin, {horizontal, vertical, depth}});
                    enters = enters || sign == inward;
                    contained = contained && sign != -inward;
                }
            }
        }
        if (!enters) {
            return 0;
        }
    }
    if (contained) {
        return boxVolume(box);
    }
    return std::nullopt;
}
} // namespace

double intersectVolume(const MaterialVolume& volume, SpaceBox box) {
    const auto bounds = volumeBounds(volume);
    constexpr double relativeWidth = 0x1p-8;
    bool narrow = false;
    bool contained = true;
    for (auto component : coordinates) {
        const double lower = std::max(box.lowerMeters.*component, bounds.lowerMeters.*component);
        const double upper = std::min(box.upperMeters.*component, bounds.upperMeters.*component);
        if (upper <= lower) {
            return 0;
        }
        contained = contained && lower == bounds.lowerMeters.*component && upper == bounds.upperMeters.*component;
        // Switch arithmetic before coordinate subtraction costs more than eight bits.
        narrow =
            narrow || upper - lower < (bounds.upperMeters.*component - bounds.lowerMeters.*component) * relativeWidth;
    }
    if (contained) {
        return materialVolumeCubicMeters(volume);
    }
    if (!narrow) {
        const double result = intersection<double>(volume, box, bounds);
        const double total = materialVolumeCubicMeters(volume);
        // An oblique corner can also leave a tiny cut when both bounding boxes are large.
        if (result > total * relativeWidth * relativeWidth * relativeWidth && result <= boxVolume(box) &&
            result <= total) {
            return result;
        }
    }
    if (const auto classified = classifyBox(volume, box)) {
        return *classified;
    }
    // Boost.Multiprecision (credits.md). Keep rational intersections through all cuts.
    const auto result = intersection<boost::multiprecision::cpp_rational>(volume, box, bounds);
    if (result == 0) {
        return 0;
    }
    // Normalize separately so a large numerator or denominator cannot overflow
    // before their quotient is taken. Both are positive for a nonzero volume.
    const auto top = numerator(result);
    const auto bottom = denominator(result);
    const int topScale = static_cast<int>(boost::multiprecision::msb(top));
    const int bottomScale = static_cast<int>(boost::multiprecision::msb(bottom));
    const double rounded =
        std::ldexp(scaledInteger(top, topScale) / scaledInteger(bottom, bottomScale), topScale - bottomScale);
    if (rounded == 0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return rounded;
}
} // namespace derivean::world
