#pragma once

#include "multiscale-field/fn/InternalMultiscaleFieldMath.hpp"
#include "surface-anchor-slot/constant/SurfaceAnchorSlotConstants.hpp"
#include "surface-anchor-slot/schema/SurfaceAnchorSlotScaleBand.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceAnchorSlot::detail {

using multiscaleField::detail::convertHashToUnit;
using multiscaleField::detail::evaluateSmoothStep;
using multiscaleField::detail::hashThreeDimensionalLatticeNode;
using multiscaleField::detail::mixDeterministicSeedBits;
using multiscaleField::detail::sanitizeFiniteScalar;
using multiscaleField::detail::sanitizeUnitScalar;

[[nodiscard]] inline double evaluateQuinticLatticeNoiseSigned(const core::Vector3Double& pointMeters,
                                                              double wavelengthMeters, std::uint64_t planetSeed,
                                                              std::uint64_t domainSalt) noexcept {
    const double safeWavelength = std::max(sanitizeFiniteScalar(wavelengthMeters, 1.0), 1.0e-3);
    const double scaledX = sanitizeFiniteScalar(pointMeters.coordinateX, 0.0) / safeWavelength;
    const double scaledY = sanitizeFiniteScalar(pointMeters.coordinateY, 0.0) / safeWavelength;
    const double scaledZ = sanitizeFiniteScalar(pointMeters.coordinateZ, 0.0) / safeWavelength;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto baseX = static_cast<std::int64_t>(floorX);
    const auto baseY = static_cast<std::int64_t>(floorY);
    const auto baseZ = static_cast<std::int64_t>(floorZ);
    const auto quintic = [](double fraction) noexcept {
        return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    };
    const double weightX = quintic(std::clamp(scaledX - floorX, 0.0, 1.0));
    const double weightY = quintic(std::clamp(scaledY - floorY, 0.0, 1.0));
    const double weightZ = quintic(std::clamp(scaledZ - floorZ, 0.0, 1.0));
    const std::uint64_t combinedSeed = mixDeterministicSeedBits(planetSeed ^ domainSalt);

    const auto cornerSigned = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return 2.0 * convertHashToUnit(hashThreeDimensionalLatticeNode(baseX + offsetX, baseY + offsetY,
                                                                       baseZ + offsetZ, combinedSeed)) -
               1.0;
    };
    const double blendX00 = std::lerp(cornerSigned(0, 0, 0), cornerSigned(1, 0, 0), weightX);
    const double blendX10 = std::lerp(cornerSigned(0, 1, 0), cornerSigned(1, 1, 0), weightX);
    const double blendX01 = std::lerp(cornerSigned(0, 0, 1), cornerSigned(1, 0, 1), weightX);
    const double blendX11 = std::lerp(cornerSigned(0, 1, 1), cornerSigned(1, 1, 1), weightX);
    const double blendY0 = std::lerp(blendX00, blendX10, weightY);
    const double blendY1 = std::lerp(blendX01, blendX11, weightY);
    return std::lerp(blendY0, blendY1, weightZ);
}

[[nodiscard]] inline core::Vector3Double resolveUnitNormal(const core::Vector3Double& candidateNormal) noexcept {
    if (std::isfinite(candidateNormal.coordinateX) && std::isfinite(candidateNormal.coordinateY) &&
        std::isfinite(candidateNormal.coordinateZ)) {
        const double lengthValue = core::computeVectorLength(candidateNormal);
        if (lengthValue > 1.0e-9) {
            return core::scaleVector(candidateNormal, 1.0 / lengthValue);
        }
    }
    return core::Vector3Double{0.0, 1.0, 0.0};
}

[[nodiscard]] inline core::Vector3Double resolveOrthonormalTangent(const core::Vector3Double& candidateTangent,
                                                                   const core::Vector3Double& unitNormal) noexcept {
    if (std::isfinite(candidateTangent.coordinateX) && std::isfinite(candidateTangent.coordinateY) &&
        std::isfinite(candidateTangent.coordinateZ)) {
        const core::Vector3Double projected = core::projectOntoTangentPlane(candidateTangent, unitNormal);
        const double projectedLength = core::computeVectorLength(projected);
        if (projectedLength > 1.0e-9) {
            return core::scaleVector(projected, 1.0 / projectedLength);
        }
    }
    const core::Vector3Double fallbackAxis = std::abs(unitNormal.coordinateY) < 0.90
                                                 ? core::Vector3Double{0.0, 1.0, 0.0}
                                                 : core::Vector3Double{1.0, 0.0, 0.0};
    return core::normalizeVector(core::projectOntoTangentPlane(fallbackAxis, unitNormal));
}

[[nodiscard]] inline double resolveScaleBandCellSpacingMeters(SurfaceAnchorSlotScaleBand scaleBand) noexcept {
    switch (scaleBand) {
    case SurfaceAnchorSlotScaleBand::Micro:
        return surfaceAnchorMicroCellSpacingMeters;
    case SurfaceAnchorSlotScaleBand::Medium:
        return surfaceAnchorMediumCellSpacingMeters;
    case SurfaceAnchorSlotScaleBand::Macro:
        return surfaceAnchorMacroCellSpacingMeters;
    }
    return surfaceAnchorMediumCellSpacingMeters;
}

inline void resolveScaleBandRadiiMeters(SurfaceAnchorSlotScaleBand scaleBand, double radiusUnitHash,
                                        float& coreRadiusOut, float& influenceRadiusOut) noexcept {
    const double clampedHash = std::clamp(radiusUnitHash, 0.0, 1.0);
    switch (scaleBand) {
    case SurfaceAnchorSlotScaleBand::Micro:
        coreRadiusOut = static_cast<float>(std::lerp(0.16, 0.78, clampedHash));
        influenceRadiusOut =
            std::min(surfaceAnchorMicroMaximumRadiusMeters, static_cast<float>(coreRadiusOut * 2.15f + 0.14f));
        break;
    case SurfaceAnchorSlotScaleBand::Medium:
        coreRadiusOut = static_cast<float>(std::lerp(3.2, 16.0, clampedHash));
        influenceRadiusOut =
            std::min(surfaceAnchorMediumMaximumRadiusMeters, static_cast<float>(coreRadiusOut * 2.10f + 2.4f));
        break;
    case SurfaceAnchorSlotScaleBand::Macro:
        coreRadiusOut = static_cast<float>(std::lerp(62.0, 260.0, clampedHash));
        influenceRadiusOut =
            std::min(surfaceAnchorMacroMaximumRadiusMeters, static_cast<float>(coreRadiusOut * 2.20f + 35.0f));
        break;
    }
    influenceRadiusOut = std::max(influenceRadiusOut, coreRadiusOut + 0.05f);
}

} // namespace derivean::engine::surfaceAnchorSlot::detail
