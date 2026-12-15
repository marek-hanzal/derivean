#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::world {

[[nodiscard]] constexpr std::size_t totalColumnCellCount(std::uint32_t columnCount,
                                                         std::uint32_t radialLayerCount) noexcept {
    return 1U + static_cast<std::size_t>(columnCount) * static_cast<std::size_t>(radialLayerCount);
}

[[nodiscard]] constexpr std::uint32_t columnCellIndex(std::uint32_t columnIndex, std::uint32_t layerIndex,
                                                      std::uint32_t radialLayerCount) noexcept {
    return 1U + columnIndex * radialLayerCount + layerIndex;
}

[[nodiscard]] constexpr std::uint32_t surfaceCellIndex(std::uint32_t columnIndex,
                                                       std::uint32_t radialLayerCount) noexcept {
    return columnCellIndex(columnIndex, radialLayerCount - 1U, radialLayerCount);
}

[[nodiscard]] inline double centralCoreVolumeCubicMeters(double coreInnerRadiusMeters) noexcept {
    return (4.0 / 3.0) * std::numbers::pi * coreInnerRadiusMeters * coreInnerRadiusMeters * coreInnerRadiusMeters;
}

[[nodiscard]] inline double columnCellVolumeCubicMeters(double solidAngleSteradians, double innerRadiusMeters,
                                                        double outerRadiusMeters) noexcept {
    const double innerCubed = innerRadiusMeters * innerRadiusMeters * innerRadiusMeters;
    const double outerCubed = outerRadiusMeters * outerRadiusMeters * outerRadiusMeters;
    return (1.0 / 3.0) * solidAngleSteradians * (outerCubed - innerCubed);
}

[[nodiscard]] inline double columnCellCentroidRadiusMeters(double innerRadiusMeters,
                                                           double outerRadiusMeters) noexcept {
    const double innerSquared = innerRadiusMeters * innerRadiusMeters;
    const double outerSquared = outerRadiusMeters * outerRadiusMeters;
    const double numerator = (outerSquared + innerSquared) * (outerRadiusMeters + innerRadiusMeters);
    const double denominator = outerSquared + outerRadiusMeters * innerRadiusMeters + innerSquared;
    return denominator > 0.0 ? (0.75 * numerator / denominator) : 0.0;
}

[[nodiscard]] inline double radialFaceAreaSquareMeters(double solidAngleSteradians, double radiusMeters) noexcept {
    return solidAngleSteradians * radiusMeters * radiusMeters;
}

[[nodiscard]] inline double lateralFaceAreaSquareMeters(double edgeArcRadians, double firstInnerRadiusMeters,
                                                        double firstOuterRadiusMeters, double secondInnerRadiusMeters,
                                                        double secondOuterRadiusMeters) noexcept {
    const double lowerRadius = std::max(firstInnerRadiusMeters, secondInnerRadiusMeters);
    const double upperRadius = std::min(firstOuterRadiusMeters, secondOuterRadiusMeters);
    if (!(upperRadius > lowerRadius)) {
        return 0.0;
    }
    return 0.5 * edgeArcRadians * (upperRadius * upperRadius - lowerRadius * lowerRadius);
}

} // namespace derivean::world
