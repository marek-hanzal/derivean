#pragma once

#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain::detail {

// Defensive O(activeEdges) clear of stale Hermite crossings before populating edges on reused thread-local grids.
struct BrickHermiteDirtyEdgeTracker {
    std::vector<std::size_t> alongX{};
    std::vector<std::size_t> alongY{};
    std::vector<std::size_t> alongZ{};

    void prepareAndClear(dualContouring::HermiteSampledGrid& gridInOut,
                         const dualContouring::DualContouringGridSpecification& specification) {
        gridInOut.edgeCrossingsAlongX.resize(dualContouring::computeEdgeAlongXCount(specification));
        gridInOut.edgeCrossingsAlongY.resize(dualContouring::computeEdgeAlongYCount(specification));
        gridInOut.edgeCrossingsAlongZ.resize(dualContouring::computeEdgeAlongZCount(specification));
        for (const std::size_t index : alongX) {
            if (index < gridInOut.edgeCrossingsAlongX.size()) {
                gridInOut.edgeCrossingsAlongX[index].valid = false;
            }
        }
        for (const std::size_t index : alongY) {
            if (index < gridInOut.edgeCrossingsAlongY.size()) {
                gridInOut.edgeCrossingsAlongY[index].valid = false;
            }
        }
        for (const std::size_t index : alongZ) {
            if (index < gridInOut.edgeCrossingsAlongZ.size()) {
                gridInOut.edgeCrossingsAlongZ[index].valid = false;
            }
        }
        alongX.clear();
        alongY.clear();
        alongZ.clear();
    }
};

// Phase-locked stride-2 sub-cell test: decides whether a fine odd-coordinate corner (cornerX, cornerY, cornerZ) can
// be safely trilinearly interpolated from its minimal bounding even corners (2 on an even edge, 4 on an even face,
// 8 inside a 2x2x2 cube). Because every shared brick face/edge depends exclusively on even corners lying on that
// shared face/edge, adjacent bricks make 100% bitwise identical skip/evaluate decisions across all 6 faces.
[[nodiscard]] inline bool tryInterpolateInactiveStrideTwoCorner(const double* cornerDistances, std::uint32_t cornerX,
                                                                std::uint32_t cornerY, std::uint32_t cornerZ,
                                                                double activeShellThresholdMeters,
                                                                double& interpolatedDistanceOut,
                                                                bool forceInterpolatePlaneEighteen = false) noexcept {
    constexpr std::size_t strideY = volumetricBrickSampledCornersPerSide;
    constexpr std::size_t strideZ = strideY * strideY;
    const std::uint32_t oddX = cornerX & 1U;
    const std::uint32_t oddY = cornerY & 1U;
    const std::uint32_t oddZ = cornerZ & 1U;
    const std::uint32_t lowerEvenX = cornerX - oddX;
    const std::uint32_t upperEvenX = cornerX + oddX;
    const std::uint32_t lowerEvenY = cornerY - oddY;
    const std::uint32_t upperEvenY = cornerY + oddY;
    const std::uint32_t lowerEvenZ = cornerZ - oddZ;
    const std::uint32_t upperEvenZ = cornerZ + oddZ;

    double minimumDistance = 1.0e30;
    double maximumDistance = -1.0e30;
    double minimumAbsoluteDistance = 1.0e30;
    double distanceSum = 0.0;
    int cornerSamples = 0;

    for (std::uint32_t evenZ = lowerEvenZ;; evenZ = upperEvenZ) {
        const std::size_t zOffset = static_cast<std::size_t>(evenZ) * strideZ;
        for (std::uint32_t evenY = lowerEvenY;; evenY = upperEvenY) {
            const std::size_t yzOffset = zOffset + static_cast<std::size_t>(evenY) * strideY;
            for (std::uint32_t evenX = lowerEvenX;; evenX = upperEvenX) {
                const double distanceMeters = cornerDistances[yzOffset + evenX];
                minimumDistance = std::min(minimumDistance, distanceMeters);
                maximumDistance = std::max(maximumDistance, distanceMeters);
                minimumAbsoluteDistance = std::min(minimumAbsoluteDistance, std::abs(distanceMeters));
                distanceSum += distanceMeters;
                ++cornerSamples;
                if (evenX == upperEvenX) {
                    break;
                }
            }
            if (evenY == upperEvenY) {
                break;
            }
        }
        if (evenZ == upperEvenZ) {
            break;
        }
    }

    if (!forceInterpolatePlaneEighteen &&
        ((minimumDistance <= 0.0 && maximumDistance > 0.0) || minimumAbsoluteDistance < activeShellThresholdMeters)) {
        return false;
    }
    interpolatedDistanceOut = distanceSum / static_cast<double>(cornerSamples);
    return true;
}

// Fast smooth-surface central-difference grid gradient for strictly interior brick edges (2 <= x,y,z <= 15, never
// touching shared seam cells 0 [corners 0..1] or 16 [corners 16..17] so neighboring bricks stay 100% seam-identical).
// Engages only when both endpoints have well-conditioned gradients aligned within ~28 deg (dot >= 0.88), falling
// back to exact 4-tap VolumeStack normals on every sharp crease, brittle fracture slot, overhang lip, or seam cell.
[[nodiscard]] inline bool tryEvaluateSmoothInteriorGridNormal(const double* cornerDistances, std::uint32_t startX,
                                                              std::uint32_t startY, std::uint32_t startZ,
                                                              std::uint32_t endX, std::uint32_t endY,
                                                              std::uint32_t endZ, double crossingFraction,
                                                              double spacingMeters,
                                                              glm::dvec3& unitNormalOut) noexcept {
    constexpr std::uint32_t minimumInteriorCorner = 2U;
    constexpr std::uint32_t maximumInteriorCorner = volumetricBrickSampledCornersPerSide - 4U; // 15U
    if (startX < minimumInteriorCorner || startX > maximumInteriorCorner || startY < minimumInteriorCorner ||
        startY > maximumInteriorCorner || startZ < minimumInteriorCorner || startZ > maximumInteriorCorner ||
        endX < minimumInteriorCorner || endX > maximumInteriorCorner || endY < minimumInteriorCorner ||
        endY > maximumInteriorCorner || endZ < minimumInteriorCorner || endZ > maximumInteriorCorner) {
        return false;
    }

    constexpr std::size_t strideY = volumetricBrickSampledCornersPerSide;
    constexpr std::size_t strideZ = strideY * strideY;
    const double minimumGradientLength = 0.25 * spacingMeters;

    const auto evaluateCornerGradient = [&](std::uint32_t cornerX, std::uint32_t cornerY, std::uint32_t cornerZ,
                                            glm::dvec3& unitGradientOut) noexcept -> bool {
        const std::size_t linearIndex =
            static_cast<std::size_t>(cornerZ) * strideZ + static_cast<std::size_t>(cornerY) * strideY + cornerX;
        const glm::dvec3 rawGradient{
            cornerDistances[linearIndex + 1U] - cornerDistances[linearIndex - 1U],
            cornerDistances[linearIndex + strideY] - cornerDistances[linearIndex - strideY],
            cornerDistances[linearIndex + strideZ] - cornerDistances[linearIndex - strideZ],
        };
        const double gradientLength = glm::length(rawGradient);
        if (!std::isfinite(gradientLength) || gradientLength < minimumGradientLength) {
            return false;
        }
        unitGradientOut = rawGradient / gradientLength;
        return true;
    };

    glm::dvec3 startNormal{};
    glm::dvec3 endNormal{};
    if (!evaluateCornerGradient(startX, startY, startZ, startNormal) ||
        !evaluateCornerGradient(endX, endY, endZ, endNormal)) {
        return false;
    }
    if (glm::dot(startNormal, endNormal) < 0.88) {
        return false;
    }
    const glm::dvec3 blended = startNormal + crossingFraction * (endNormal - startNormal);
    const double blendedLength = glm::length(blended);
    if (!std::isfinite(blendedLength) || blendedLength <= 1.0e-9) {
        return false;
    }
    unitNormalOut = blended / blendedLength;
    return true;
}

} // namespace derivean::engine::surfaceVolumetricTerrain::detail
