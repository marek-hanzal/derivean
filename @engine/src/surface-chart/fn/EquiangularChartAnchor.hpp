#pragma once

#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

// Equiangular cube-face addressing for planet-fixed tangent chart anchors (Putman & Lin 2007, §3.1).
// Used solely to keep local gnomonic chart origins deterministic across the sphere; terrain itself
// comes strictly from the authoritative VoronoiSphereGrid.
inline constexpr double chartProjectionRoundoff = 16.0 * std::numeric_limits<double>::epsilon();

[[nodiscard]] constexpr std::array<int, 3> equiangularPanelAxes(std::uint32_t panel) noexcept {
    const int normal = static_cast<int>(panel / 2U);
    const int sign = panel % 2U == 0U ? 1 : -1;
    return {(normal + 1) % 3 + 1, sign * ((normal + 2) % 3 + 1), sign * (normal + 1)};
}

[[nodiscard]] inline world::Vector3Double orientEquiangularPanelVector(std::uint32_t panel, double across, double up,
                                                                       double outward) noexcept {
    const auto axes = equiangularPanelAxes(panel);
    const std::array<double, 3> local{across, up, outward};
    std::array<double, 3> result{};
    for (unsigned axis = 0U; axis < 3U; ++axis) {
        result[static_cast<std::size_t>(std::abs(axes[axis]) - 1)] = axes[axis] > 0 ? local[axis] : -local[axis];
    }
    return {result[0], result[1], result[2]};
}

[[nodiscard]] inline double projectSignedAxis(world::Vector3Double point, int signedAxis) noexcept {
    const std::array<double, 3> values{point.coordinateX, point.coordinateY, point.coordinateZ};
    const double value = values[static_cast<std::size_t>(std::abs(signedAxis) - 1)];
    return signedAxis > 0 ? value : -value;
}

[[nodiscard]] inline std::uint32_t dominantEquiangularPanel(world::Vector3Double point) noexcept {
    const double largest =
        std::max({std::abs(point.coordinateX), std::abs(point.coordinateY), std::abs(point.coordinateZ)});
    int normal = 1;
    while (normal < 3 && largest - std::abs(projectSignedAxis(point, normal)) > chartProjectionRoundoff * largest) {
        ++normal;
    }
    return static_cast<std::uint32_t>(2 * (normal - 1) + (projectSignedAxis(point, normal) < 0.0));
}

[[nodiscard]] inline double equiangularTangentCoordinate(double index, std::uint32_t width) noexcept {
    const double centered = index - static_cast<double>(width) * 0.5;
    if (std::abs(centered) == static_cast<double>(width) * 0.5) {
        return std::copysign(1.0, centered);
    }
    return std::tan(centered * (std::numbers::pi / (2.0 * static_cast<double>(width))));
}

[[nodiscard]] inline double equiangularIndex(double tangent, std::uint32_t width) noexcept {
    const double rawIndex =
        std::clamp((0.5 + std::atan(tangent) * (2.0 / std::numbers::pi)) * width, 0.0, static_cast<double>(width));
    const double nearestInteger = std::round(rawIndex);
    return std::abs(rawIndex - nearestInteger) <= chartProjectionRoundoff * width ? nearestInteger : rawIndex;
}

[[nodiscard]] inline world::Vector3Double equiangularPanelDirection(std::uint32_t panel, double column, double row,
                                                                    std::uint32_t width) noexcept {
    return world::normalizeVector(orientEquiangularPanelVector(panel, equiangularTangentCoordinate(column, width),
                                                               equiangularTangentCoordinate(row, width), 1.0));
}

} // namespace derivean::engine::surfaceExplorer
