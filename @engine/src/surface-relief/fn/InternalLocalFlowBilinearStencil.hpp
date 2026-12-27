#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/SampleLocalSurfaceFlow.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <limits>

namespace derivean::engine::surfaceExplorer::detail {

struct LocalFlowBilinearCellStencil {
    std::size_t stride = 0U;
    std::size_t firstColumnIndex = 0U;
    std::size_t secondColumnIndex = 0U;
    std::size_t firstRowIndex = 0U;
    std::size_t secondRowIndex = 0U;
    double weightEast = 0.0;
    double weightSouth = 0.0;
    double radialDistanceMeters = 0.0;
};

[[nodiscard]] inline bool resolveLocalFlowBilinearCellStencil(const LocalSurfaceFlowSnapshot& patch,
                                                              glm::dvec3 surfaceDirection,
                                                              LocalFlowBilinearCellStencil& stencilOut) noexcept {
    glm::dvec2 localMeters{};
    if (!projectDirectionOntoLocalFlowPatch(patch, surfaceDirection, localMeters)) {
        return false;
    }
    const double radialDistance = std::hypot(localMeters.x, localMeters.y);
    if (radialDistance >= patch.halfExtentMeters) {
        return false;
    }
    const double side = static_cast<double>(patch.gridSideCells);
    const double continuousEast =
        std::clamp((localMeters.x + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const double continuousSouth =
        std::clamp((localMeters.y + patch.halfExtentMeters) / patch.cellSpacingMeters - 0.5, 0.0, side - 1.000001);
    const std::size_t firstColumnIndex = static_cast<std::size_t>(continuousEast);
    const std::size_t firstRowIndex = static_cast<std::size_t>(continuousSouth);
    const std::size_t maximumIndex = static_cast<std::size_t>(patch.gridSideCells - 1U);
    stencilOut = LocalFlowBilinearCellStencil{
        .stride = static_cast<std::size_t>(patch.gridSideCells),
        .firstColumnIndex = firstColumnIndex,
        .secondColumnIndex = std::min(firstColumnIndex + 1U, maximumIndex),
        .firstRowIndex = firstRowIndex,
        .secondRowIndex = std::min(firstRowIndex + 1U, maximumIndex),
        .weightEast = continuousEast - static_cast<double>(firstColumnIndex),
        .weightSouth = continuousSouth - static_cast<double>(firstRowIndex),
        .radialDistanceMeters = radialDistance,
    };
    return true;
}

struct LocalFlowChartCellRange {
    int startColumn = 0;
    int endColumn = -1;
    int startRow = 0;
    int endRow = -1;
    bool valid = false;
    bool conservativeFallback = false;
};

// Projects an axis-aligned chart rectangle [minimumChartMeters, maximumChartMeters] onto the padded LocalSurfaceFlow
// cell index window that can contribute to bilinear interpolation inside that rectangle.
[[nodiscard]] inline LocalFlowChartCellRange projectChartBoundsOntoLocalFlowCells(
    const LocalSurfaceFlowSnapshot& patch, const SurfaceExplorer& explorer, double radiusMeters,
    glm::dvec2 minimumChartMeters, glm::dvec2 maximumChartMeters, int paddingCells) noexcept {
    LocalFlowChartCellRange range{};
    const std::size_t side = static_cast<std::size_t>(patch.gridSideCells);
    if (side < 2U || !(patch.cellSpacingMeters > 0.0) || !(radiusMeters > 0.0) || !(patch.halfExtentMeters > 0.0)) {
        range.conservativeFallback = true;
        return range;
    }
    const double inverseRadius = 1.0 / radiusMeters;
    const std::array<glm::dvec2, 4U> chartCorners{{
        {minimumChartMeters.x, minimumChartMeters.y},
        {maximumChartMeters.x, minimumChartMeters.y},
        {minimumChartMeters.x, maximumChartMeters.y},
        {maximumChartMeters.x, maximumChartMeters.y},
    }};
    double minimumLocalEast = std::numeric_limits<double>::infinity();
    double maximumLocalEast = -std::numeric_limits<double>::infinity();
    double minimumLocalSouth = std::numeric_limits<double>::infinity();
    double maximumLocalSouth = -std::numeric_limits<double>::infinity();
    for (const glm::dvec2& corner : chartCorners) {
        const glm::dvec3 direction = glm::normalize(explorer.up + (corner.x * inverseRadius) * explorer.east +
                                                    (corner.y * inverseRadius) * explorer.south);
        const double normalDot = glm::dot(direction, patch.centerDirectionUnit);
        if (!(normalDot > 0.2)) {
            range.conservativeFallback = true;
            return range;
        }
        const double scale = patch.planetRadiusMeters / normalDot;
        const double localEast = glm::dot(direction, patch.eastAxisUnit) * scale;
        const double localSouth = glm::dot(direction, patch.southAxisUnit) * scale;
        minimumLocalEast = std::min(minimumLocalEast, localEast);
        maximumLocalEast = std::max(maximumLocalEast, localEast);
        minimumLocalSouth = std::min(minimumLocalSouth, localSouth);
        maximumLocalSouth = std::max(maximumLocalSouth, localSouth);
    }
    if (maximumLocalEast < -patch.halfExtentMeters || minimumLocalEast > patch.halfExtentMeters ||
        maximumLocalSouth < -patch.halfExtentMeters || minimumLocalSouth > patch.halfExtentMeters) {
        return range;
    }
    const double clampedMinimumEast = std::clamp(minimumLocalEast, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMaximumEast = std::clamp(maximumLocalEast, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMinimumSouth = std::clamp(minimumLocalSouth, -patch.halfExtentMeters, patch.halfExtentMeters);
    const double clampedMaximumSouth = std::clamp(maximumLocalSouth, -patch.halfExtentMeters, patch.halfExtentMeters);
    const auto toCellIndex = [&](double localMeters) noexcept -> int {
        return static_cast<int>(std::floor((localMeters + patch.halfExtentMeters) / patch.cellSpacingMeters));
    };
    const int maximumCell = static_cast<int>(side - 1U);
    range.startColumn = std::clamp(toCellIndex(clampedMinimumEast) - paddingCells, 0, maximumCell);
    range.endColumn = std::clamp(toCellIndex(clampedMaximumEast) + paddingCells, 0, maximumCell);
    range.startRow = std::clamp(toCellIndex(clampedMinimumSouth) - paddingCells, 0, maximumCell);
    range.endRow = std::clamp(toCellIndex(clampedMaximumSouth) + paddingCells, 0, maximumCell);
    range.valid = range.startColumn <= range.endColumn && range.startRow <= range.endRow;
    return range;
}

inline void mixLocalSurfaceFlowSignatureValue(std::uint64_t& signatureInOut, std::uint64_t value) noexcept {
    signatureInOut ^= value + 0x9E3779B97F4A7C15ULL + (signatureInOut << 6U) + (signatureInOut >> 2U);
}

inline void mixLocalSurfaceFlowSignatureDouble(std::uint64_t& signatureInOut, double value) noexcept {
    mixLocalSurfaceFlowSignatureValue(signatureInOut, std::bit_cast<std::uint64_t>(value == 0.0 ? 0.0 : value));
}

inline void mixLocalSurfaceFlowFrameGeometrySignature(std::uint64_t& signatureInOut,
                                                      const LocalSurfaceFlowSnapshot& localFlow) noexcept {
    mixLocalSurfaceFlowSignatureValue(signatureInOut, static_cast<std::uint64_t>(localFlow.fluidKind));
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.centerDirectionUnit.x);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.centerDirectionUnit.y);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.centerDirectionUnit.z);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.eastAxisUnit.x);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.eastAxisUnit.y);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.eastAxisUnit.z);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.southAxisUnit.x);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.southAxisUnit.y);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.southAxisUnit.z);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.halfExtentMeters);
    mixLocalSurfaceFlowSignatureDouble(signatureInOut, localFlow.cellSpacingMeters);
    mixLocalSurfaceFlowSignatureValue(signatureInOut, localFlow.gridSideCells);
}

} // namespace derivean::engine::surfaceExplorer::detail
