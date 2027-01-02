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

// Exact 32-bit PCG integer hash matching GPU WorldLockedLatticeNoise3D.slang hashSparseSdfInteger bit-for-bit.
[[nodiscard]] inline std::uint32_t hashSurfaceAnchorPcgInteger32(std::uint32_t value) noexcept {
    const std::uint32_t state = value * 747796405U + 2891336453U;
    const std::uint32_t word = ((state >> ((state >> 28U) + 4U)) ^ state) * 277803737U;
    return (word >> 22U) ^ word;
}

// World-locked 3D quintic lattice noise matching GPU EvaluateSurfaceAnchorSlotCommon.slang &
// WorldLockedLatticeNoise3D.slang bit-for-bit on corner hashes, seed folding, and 24-bit mantissa normalization.
[[nodiscard]] inline double evaluateGpuMatchedQuinticLatticeNoiseSigned(const core::Vector3Double& pointMeters,
                                                                        double wavelengthMeters,
                                                                        std::uint64_t planetSeed,
                                                                        std::uint32_t seedSalt32) noexcept {
    const double safeWavelength = std::max(sanitizeFiniteScalar(wavelengthMeters, 1.0), 1.0e-3);
    const double scaledX = sanitizeFiniteScalar(pointMeters.coordinateX, 0.0) / safeWavelength;
    const double scaledY = sanitizeFiniteScalar(pointMeters.coordinateY, 0.0) / safeWavelength;
    const double scaledZ = sanitizeFiniteScalar(pointMeters.coordinateZ, 0.0) / safeWavelength;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto baseX = static_cast<std::int32_t>(floorX);
    const auto baseY = static_cast<std::int32_t>(floorY);
    const auto baseZ = static_cast<std::int32_t>(floorZ);
    const auto quintic = [](double fraction) noexcept {
        return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    };
    const double weightX = quintic(std::clamp(scaledX - floorX, 0.0, 1.0));
    const double weightY = quintic(std::clamp(scaledY - floorY, 0.0, 1.0));
    const double weightZ = quintic(std::clamp(scaledZ - floorZ, 0.0, 1.0));

    const std::uint32_t foldedPlanetSeed =
        static_cast<std::uint32_t>(planetSeed & 0xFFFFFFFFULL) ^ static_cast<std::uint32_t>(planetSeed >> 32U);
    const std::uint32_t combinedSeed = seedSalt32 ^ foldedPlanetSeed;

    const std::uint32_t hashX0 = hashSurfaceAnchorPcgInteger32(static_cast<std::uint32_t>(baseX) ^ combinedSeed);
    const std::uint32_t hashX1 = hashSurfaceAnchorPcgInteger32(static_cast<std::uint32_t>(baseX + 1) ^ combinedSeed);
    const std::uint32_t y0Term = static_cast<std::uint32_t>(baseY) * 374761393U;
    const std::uint32_t y1Term = static_cast<std::uint32_t>(baseY + 1) * 374761393U;
    const std::uint32_t z0Term = static_cast<std::uint32_t>(baseZ) * 668265263U;
    const std::uint32_t z1Term = static_cast<std::uint32_t>(baseZ + 1) * 668265263U;

    const std::uint32_t hash00 = hashSurfaceAnchorPcgInteger32(hashX0 ^ y0Term);
    const std::uint32_t hash10 = hashSurfaceAnchorPcgInteger32(hashX1 ^ y0Term);
    const std::uint32_t hash01 = hashSurfaceAnchorPcgInteger32(hashX0 ^ y1Term);
    const std::uint32_t hash11 = hashSurfaceAnchorPcgInteger32(hashX1 ^ y1Term);

    constexpr double scale = 2.0 / 16777215.0;
    const auto decodeCorner = [](std::uint32_t mixedHash) noexcept {
        return static_cast<double>(hashSurfaceAnchorPcgInteger32(mixedHash) & 0x00FFFFFFU) * scale - 1.0;
    };
    const double blendX00 = std::lerp(decodeCorner(hash00 ^ z0Term), decodeCorner(hash10 ^ z0Term), weightX);
    const double blendX10 = std::lerp(decodeCorner(hash01 ^ z0Term), decodeCorner(hash11 ^ z0Term), weightX);
    const double blendX01 = std::lerp(decodeCorner(hash00 ^ z1Term), decodeCorner(hash10 ^ z1Term), weightX);
    const double blendX11 = std::lerp(decodeCorner(hash01 ^ z1Term), decodeCorner(hash11 ^ z1Term), weightX);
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
