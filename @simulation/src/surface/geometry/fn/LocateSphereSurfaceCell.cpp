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
    const double strongestNormal = std::max({
        std::abs(earthFixedDirection.coordinateX), std::abs(earthFixedDirection.coordinateY),
        std::abs(earthFixedDirection.coordinateZ),
    });
    if (strongestNormal == 0.0) {
        return std::nullopt;
    }
    const double cellsPerFace = static_cast<double>(tilesPerFace) * kSphereSurfaceCellsPerTile;
    constexpr double faceAngleRadians = std::numbers::pi / 2.0;
    // The chart-angle gradient has norm at most sqrt(3) on the unit face. Allow
    // 1e-13 direction error plus host rounding without moving any cell center.
    constexpr double projectionTieToleranceRadians = 2.5e-13;
    // On the strongest face a candidate axis is within the seam band when its
    // chart angle reaches pi/4 minus the same tolerance used for lattice lines.
    static const double minimumNormalRatio = std::tan(faceAngleRadians / 2.0 - projectionTieToleranceRadians);
    const double tieToleranceInCells = (projectionTieToleranceRadians / faceAngleRadians) * cellsPerFace;
    for (std::uint32_t faceIndex = 0; faceIndex < kSphereSurfaceFaceFrames.size(); ++faceIndex) {
        const auto& faceFrame = kSphereSurfaceFaceFrames[faceIndex];
        const double faceNormal = math::computeDotProduct(earthFixedDirection, faceFrame[0]);
        if (faceNormal / strongestNormal < minimumNormalRatio) {
            continue;
        }
        const auto chartCell = [&](const math::Vector3Double& axis) {
            const double tangent = math::computeDotProduct(earthFixedDirection, axis) / faceNormal;
            double latticeCoordinate = (std::atan(tangent) / faceAngleRadians + 0.5) * cellsPerFace;
            const double nearestBoundary = std::round(latticeCoordinate);
            if (std::abs(latticeCoordinate - nearestBoundary) <= tieToleranceInCells) {
                latticeCoordinate = nearestBoundary;
            }
            return static_cast<std::uint64_t>(std::clamp(latticeCoordinate, 0.0, cellsPerFace - 1.0));
        };
        return SphereSurfaceFaceCoordinate{chartCell(faceFrame[1]), chartCell(faceFrame[2]), faceIndex};
    }
    return std::nullopt;
}

} // namespace derivean::simulation::surface
