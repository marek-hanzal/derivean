#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <limits>
#include <numbers>

namespace derivean::world {

// Signed axes are one-based. Local axes run across, up and out of each panel, respectively.
[[nodiscard]] constexpr std::array<int, 3> frameAxes(std::uint32_t block) noexcept {
    if (block == centerBlock) {
        return {1, 2, 3};
    }
    const int normal = static_cast<int>(block / 2);
    const int sign = block % 2 == 0 ? 1 : -1;
    return {(normal + 1) % 3 + 1, sign * ((normal + 2) % 3 + 1), sign * (normal + 1)};
}

[[nodiscard]] inline Vector3Double orientVector(std::uint32_t block, double across, double up,
                                                double outward) noexcept {
    const auto axes = frameAxes(block);
    const std::array<double, 3> local{across, up, outward};
    std::array<double, 3> result{};
    for (unsigned axis = 0; axis < 3; ++axis) {
        result[std::abs(axes[axis]) - 1] = axes[axis] > 0 ? local[axis] : -local[axis];
    }
    return {result[0], result[1], result[2]};
}

[[nodiscard]] inline double projectAxis(Vector3Double point, int signedAxis) noexcept {
    const std::array<double, 3> values{point.coordinateX, point.coordinateY, point.coordinateZ};
    const double value = values[std::abs(signedAxis) - 1];
    return signedAxis > 0 ? value : -value;
}

// Allow roundoff of normalized directions, inverse projections and geographic round trips.
// Snap only to representable cuts. Distinct leaf centres remain more than 100,000 bounds apart
// on the 42-wide angular grid.
inline constexpr double projectionRoundoff = 16. * std::numeric_limits<double>::epsilon();

[[nodiscard]] inline double nearestCut(double index) noexcept {
    constexpr double subdivisions = 1u << maximumRefinements;
    return std::round(index * subdivisions) / subdivisions;
}

[[nodiscard]] inline double resolveCut(double index, double uncertainty) noexcept {
    const double cut = nearestCut(index);
    return std::abs(index - cut) <= uncertainty ? cut : index;
}

[[nodiscard]] inline std::uint32_t dominantPanel(Vector3Double point) noexcept {
    const double largest =
        std::max({std::abs(point.coordinateX), std::abs(point.coordinateY), std::abs(point.coordinateZ)});
    int normal = 1;
    while (normal < 3 && largest - std::abs(projectAxis(point, normal)) > projectionRoundoff * largest) {
        ++normal;
    }
    return static_cast<std::uint32_t>(2 * (normal - 1) + (projectAxis(point, normal) < 0));
}

// Symmetric evaluation gives identical shared endpoints even on reversed panel axes.
[[nodiscard]] inline double tangentCoordinate(double index, std::uint32_t width) noexcept {
    const double centered = index - width * 0.5;
    if (std::abs(centered) == width * 0.5) {
        return std::copysign(1., centered);
    }
    return std::tan(centered * (std::numbers::pi / 2 / width));
}

[[nodiscard]] inline double angularIndex(double tangent, std::uint32_t width) noexcept {
    const double index =
        std::clamp((0.5 + std::atan(tangent) * (2 / std::numbers::pi)) * width, 0., static_cast<double>(width));
    return resolveCut(index, projectionRoundoff * width);
}

[[nodiscard]] inline Vector3Double panelDirection(std::uint32_t panel, double column, double row,
                                                  std::uint32_t width) noexcept {
    return normalizeVector(orientVector(panel, tangentCoordinate(column, width), tangentCoordinate(row, width), 1.));
}

[[nodiscard]] inline std::uint32_t surfaceIndex(std::uint32_t width, std::uint32_t panel, std::uint32_t column,
                                                std::uint32_t row) noexcept {
    return (panel * width + row) * width + column;
}

} // namespace derivean::world
