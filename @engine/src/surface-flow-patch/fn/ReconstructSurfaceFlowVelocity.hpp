#pragma once

#include "surface-flow-patch/fn/AdvanceSurfaceFlowMomentumOperators.hpp"
#include "surface-flow/constant/SurfaceFlowConstants.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>
#include <span>

namespace derivean::engine::surfaceFlowPatch {

// Kurganov & Petrova (2007, Eq. 2.17) smooth thin-film velocity desingularization scale [m] and physical speed caps.
inline constexpr double velocityRegularizationDepthMeters = 0.02;
inline constexpr double maximumReconstructedWaterSpeedMetersPerSecond = 8.0;
inline constexpr double maximumReconstructedWaterFroudeNumber = 4.0;

struct ReconstructedCellVelocityAndConvergence {
    float velocityEastMetersPerSecond = 0.0f;
    float velocitySouthMetersPerSecond = 0.0f;
    double fluxConvergenceMetersPerSecond = 0.0;
};

struct OwnerTangentVelocityProjectionMatrix {
    float eastFromOwnerEast = 1.0f;
    float eastFromOwnerSouth = 0.0f;
    float southFromOwnerEast = 0.0f;
    float southFromOwnerSouth = 1.0f;
};

// Builds the exact 2x2 tangent projection matrix mapping owner-tile (east, south) velocity components into a target
// snapshot's (east, south) orthonormal tangent basis across same-face or 90-degree-rotated cube-face seams.
[[nodiscard]] inline OwnerTangentVelocityProjectionMatrix buildOwnerTangentVelocityProjectionMatrix(
    glm::dvec3 ownerEastAxisUnit, glm::dvec3 ownerSouthAxisUnit, glm::dvec3 targetEastAxisUnit,
    glm::dvec3 targetSouthAxisUnit) noexcept {
    return OwnerTangentVelocityProjectionMatrix{
        .eastFromOwnerEast = static_cast<float>(glm::dot(targetEastAxisUnit, ownerEastAxisUnit)),
        .eastFromOwnerSouth = static_cast<float>(glm::dot(targetEastAxisUnit, ownerSouthAxisUnit)),
        .southFromOwnerEast = static_cast<float>(glm::dot(targetSouthAxisUnit, ownerEastAxisUnit)),
        .southFromOwnerSouth = static_cast<float>(glm::dot(targetSouthAxisUnit, ownerSouthAxisUnit)),
    };
}

inline void projectOwnerVelocityIntoTargetFrame(const OwnerTangentVelocityProjectionMatrix& projectionMatrix,
                                                float ownerVelocityEastMetersPerSecond,
                                                float ownerVelocitySouthMetersPerSecond,
                                                float& targetVelocityEastMetersPerSecondOut,
                                                float& targetVelocitySouthMetersPerSecondOut) noexcept {
    constexpr float maximumComponentSpeed = static_cast<float>(maximumReconstructedWaterSpeedMetersPerSecond);
    const float projectedEast = projectionMatrix.eastFromOwnerEast * ownerVelocityEastMetersPerSecond +
                                projectionMatrix.eastFromOwnerSouth * ownerVelocitySouthMetersPerSecond;
    const float projectedSouth = projectionMatrix.southFromOwnerEast * ownerVelocityEastMetersPerSecond +
                                 projectionMatrix.southFromOwnerSouth * ownerVelocitySouthMetersPerSecond;
    targetVelocityEastMetersPerSecondOut =
        std::isfinite(projectedEast) ? std::clamp(projectedEast, -maximumComponentSpeed, maximumComponentSpeed) : 0.0f;
    targetVelocitySouthMetersPerSecondOut =
        std::isfinite(projectedSouth) ? std::clamp(projectedSouth, -maximumComponentSpeed, maximumComponentSpeed)
                                      : 0.0f;
}

// Reconstructs cell-centered Arakawa C-grid horizontal water velocity (east, south) [m/s] and conservative flux
// convergence -div(q) [m/s] directly from staggered edge unit discharges and mobile depth using Kurganov & Petrova
// (2007, Eq. 2.17) smooth thin-film desingularization. Returns exact (0, 0, 0) on dry cells.
[[nodiscard]] inline ReconstructedCellVelocityAndConvergence reconstructCellCenterVelocityAndConvergence(
    double mobileDepthMeters, double gravityMetersPerSecondSquared, std::span<const double> internalDischarges,
    std::uint32_t gridSideCells, double cellSpacingMeters, std::uint32_t row, std::uint32_t column,
    const TileFourBorderDischarges* borderDischarges = nullptr) noexcept {
    if (!std::isfinite(mobileDepthMeters) ||
        !(mobileDepthMeters > simulation::surfaceFlow::defaultWettingThresholdMeters) || gridSideCells < 2U ||
        internalDischarges.empty()) {
        return {};
    }

    const std::size_t expectedEdgeCount =
        2U * static_cast<std::size_t>(gridSideCells) * static_cast<std::size_t>(gridSideCells - 1U);
    if (internalDischarges.size() < expectedEdgeCount) {
        return {};
    }

    const bool hasWestFace = (column > 0U) || (borderDischarges != nullptr && borderDischarges->west.valid());
    const bool hasEastFace =
        (column + 1U < gridSideCells) || (borderDischarges != nullptr && borderDischarges->east.valid());
    const double westDischarge = column > 0U
                                     ? internalDischarges[horizontalInternalEdgeIndex(row, column - 1U, gridSideCells)]
                                     : (hasWestFace ? borderDischarges->west.readAxisAlignedDischarge(row) : 0.0);
    const double eastDischarge = (column + 1U < gridSideCells)
                                     ? internalDischarges[horizontalInternalEdgeIndex(row, column, gridSideCells)]
                                     : (hasEastFace ? borderDischarges->east.readAxisAlignedDischarge(row) : 0.0);

    const bool hasNorthFace = (row > 0U) || (borderDischarges != nullptr && borderDischarges->north.valid());
    const bool hasSouthFace =
        (row + 1U < gridSideCells) || (borderDischarges != nullptr && borderDischarges->south.valid());
    const double northDischarge = row > 0U
                                      ? internalDischarges[verticalInternalEdgeIndex(row - 1U, column, gridSideCells)]
                                      : (hasNorthFace ? borderDischarges->north.readAxisAlignedDischarge(column) : 0.0);
    const double southDischarge = (row + 1U < gridSideCells)
                                      ? internalDischarges[verticalInternalEdgeIndex(row, column, gridSideCells)]
                                      : (hasSouthFace ? borderDischarges->south.readAxisAlignedDischarge(column) : 0.0);

    const double centeredEastDischarge = (hasWestFace && hasEastFace)
                                             ? (0.5 * (westDischarge + eastDischarge))
                                             : (hasWestFace ? westDischarge : (hasEastFace ? eastDischarge : 0.0));
    const double centeredSouthDischarge = (hasNorthFace && hasSouthFace)
                                              ? (0.5 * (northDischarge + southDischarge))
                                              : (hasNorthFace ? northDischarge : (hasSouthFace ? southDischarge : 0.0));

    const double safeSpacingMeters = std::max(cellSpacingMeters, 1.0e-3);
    const double eastConvergenceMetersPerSecond =
        (hasWestFace && hasEastFace) ? ((westDischarge - eastDischarge) / safeSpacingMeters) : 0.0;
    const double southConvergenceMetersPerSecond =
        (hasNorthFace && hasSouthFace) ? ((northDischarge - southDischarge) / safeSpacingMeters) : 0.0;
    const double fluxConvergenceMetersPerSecond = eastConvergenceMetersPerSecond + southConvergenceMetersPerSecond;

    double inverseRegularizedDepthPerMeter = 0.0;
    if (mobileDepthMeters >= velocityRegularizationDepthMeters) {
        inverseRegularizedDepthPerMeter = 1.0 / mobileDepthMeters;
    } else {
        const double depthRatio = mobileDepthMeters / velocityRegularizationDepthMeters;
        const double depthRatioSquared = depthRatio * depthRatio;
        const double depthRatioFourth = depthRatioSquared * depthRatioSquared;
        inverseRegularizedDepthPerMeter = (std::numbers::sqrt2 * depthRatio) /
                                          (velocityRegularizationDepthMeters * std::sqrt(1.0 + depthRatioFourth));
    }

    double velocityEastMetersPerSecond = centeredEastDischarge * inverseRegularizedDepthPerMeter;
    double velocitySouthMetersPerSecond = centeredSouthDischarge * inverseRegularizedDepthPerMeter;
    const double safeGravityMetersPerSecondSquared =
        (std::isfinite(gravityMetersPerSecondSquared) && gravityMetersPerSecondSquared > 1.0e-3)
            ? gravityMetersPerSecondSquared
            : 9.80665;
    const double maximumAllowedSpeedMetersPerSecond =
        std::min(maximumReconstructedWaterSpeedMetersPerSecond,
                 maximumReconstructedWaterFroudeNumber *
                     std::sqrt(safeGravityMetersPerSecondSquared *
                               std::max(mobileDepthMeters, velocityRegularizationDepthMeters)));
    const double speedMetersPerSecond = std::hypot(velocityEastMetersPerSecond, velocitySouthMetersPerSecond);
    if (!std::isfinite(speedMetersPerSecond)) {
        return {};
    }
    if (speedMetersPerSecond > maximumAllowedSpeedMetersPerSecond && speedMetersPerSecond > 1.0e-12) {
        const double scaleFactor = maximumAllowedSpeedMetersPerSecond / speedMetersPerSecond;
        velocityEastMetersPerSecond *= scaleFactor;
        velocitySouthMetersPerSecond *= scaleFactor;
    }

    return ReconstructedCellVelocityAndConvergence{
        .velocityEastMetersPerSecond = static_cast<float>(velocityEastMetersPerSecond),
        .velocitySouthMetersPerSecond = static_cast<float>(velocitySouthMetersPerSecond),
        .fluxConvergenceMetersPerSecond =
            std::isfinite(fluxConvergenceMetersPerSecond) ? fluxConvergenceMetersPerSecond : 0.0,
    };
}

} // namespace derivean::engine::surfaceFlowPatch
