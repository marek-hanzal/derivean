#include "surface/geometry/fn/LocateSphereSurfaceCell.hpp"

#include "math/fn/Vector3DoubleOperations.hpp"
#include "surface/geometry/constant/SphereSurfaceFaceFrames.hpp"
#include "surface/geometry/fn/SphereSurfaceGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::surface {

std::optional<SphereSurfaceFaceCoordinate> locateSphereSurfaceCell(
    const math::Vector3Double& earthFixedDirection, std::uint32_t tilesPerFace
) noexcept {
    if (!isSphereSurfaceTileResolution(tilesPerFace) ||
        !std::isfinite(earthFixedDirection.coordinateX) || !std::isfinite(earthFixedDirection.coordinateY) ||
        !std::isfinite(earthFixedDirection.coordinateZ)) {
        return std::nullopt;
    }
    double strongestNormal = 0.0;
    std::uint32_t faceIndex = 0;
    for (std::uint32_t candidateIndex = 0; candidateIndex < kSphereSurfaceFaceFrames.size(); ++candidateIndex) {
        const double normal = math::computeDotProduct(earthFixedDirection, kSphereSurfaceFaceFrames[candidateIndex][0]);
        if (normal > strongestNormal) {
            strongestNormal = normal;
            faceIndex = candidateIndex;
        }
    }
    if (strongestNormal == 0.0) {
        return std::nullopt;
    }
    const double cellsPerFace = static_cast<double>(tilesPerFace) * kSphereSurfaceCellsPerTile;
    constexpr double faceAngleRadians = std::numbers::pi / 2.0;
    // The chart-angle gradient has norm at most sqrt(3) on the unit face. Allow
    // 1e-13 direction error plus host rounding without moving any cell center.
    constexpr double projectionTieToleranceRadians = 2.5e-13;
    const double tieToleranceInCells = (projectionTieToleranceRadians / faceAngleRadians) * cellsPerFace;
    const auto chartCell = [&](const math::Vector3Double& axis) {
        const double tangent = math::computeDotProduct(earthFixedDirection, axis) / strongestNormal;
        double latticeCoordinate = (std::atan(tangent) / faceAngleRadians + 0.5) * cellsPerFace;
        const double nearestBoundary = std::round(latticeCoordinate);
        if (std::abs(latticeCoordinate - nearestBoundary) <= tieToleranceInCells) {
            latticeCoordinate = nearestBoundary;
        }
        return static_cast<std::uint64_t>(std::clamp(latticeCoordinate, 0.0, cellsPerFace - 1.0));
    };
    return SphereSurfaceFaceCoordinate{
        chartCell(kSphereSurfaceFaceFrames[faceIndex][1]), chartCell(kSphereSurfaceFaceFrames[faceIndex][2]), faceIndex,
    };
}

} // namespace derivean::simulation::surface
