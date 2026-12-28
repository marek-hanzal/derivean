#pragma once

#include "brittle-discontinuity/constant/BrittleDiscontinuityConstants.hpp"
#include "brittle-discontinuity/schema/StructuralShellSite.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <type_traits>

namespace derivean::engine::brittleDiscontinuity {

[[nodiscard]] inline double evaluateSmoothRamp(double lowerThreshold, double upperThreshold,
                                               double inputValue) noexcept {
    if (!(upperThreshold > lowerThreshold)) {
        return inputValue >= upperThreshold ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((inputValue - lowerThreshold) / (upperThreshold - lowerThreshold), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// C^2 flat-top compact-support envelope: exact 1.0 inside plateauRadiusMeters, quintic taper to exact 0.0 at
// cutoffRadiusMeters so near-field Okada jumps remain undistorted while guaranteeing bit-exact 3x3x3 tile continuity.
[[nodiscard]] inline double evaluateFlatTopCompactEnvelope(double distanceMeters, double plateauRadiusMeters,
                                                           double cutoffRadiusMeters) noexcept {
    if (!(cutoffRadiusMeters > 0.0)) {
        return 1.0;
    }
    if (distanceMeters >= cutoffRadiusMeters) {
        return 0.0;
    }
    if (distanceMeters <= plateauRadiusMeters) {
        return 1.0;
    }
    const double transitionSpan = std::max(cutoffRadiusMeters - plateauRadiusMeters, 1.0e-9);
    const double fraction = std::clamp((distanceMeters - plateauRadiusMeters) / transitionSpan, 0.0, 1.0);
    const double quinticStep = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    return 1.0 - quinticStep;
}

[[nodiscard]] inline std::uint64_t finalizeDeterministicBitMix(std::uint64_t stateBits) noexcept {
    stateBits ^= stateBits >> 33U;
    stateBits *= 0xFF51AFD7ED558CCDULL;
    stateBits ^= stateBits >> 33U;
    stateBits *= 0xC4CEB9FE1A85EC53ULL;
    return stateBits ^ (stateBits >> 33U);
}

[[nodiscard]] inline std::uint64_t hashStructuralLatticeCoordinate(std::int64_t cellIndexX, std::int64_t cellIndexY,
                                                                   std::int64_t cellIndexZ,
                                                                   std::uint64_t tierSeed) noexcept {
    const std::uint64_t mixedSeed = tierSeed ^ 0xA24BAED4963EE407ULL;
    const std::uint64_t laneX = finalizeDeterministicBitMix(static_cast<std::uint64_t>(cellIndexX) ^ mixedSeed);
    const std::uint64_t laneY =
        finalizeDeterministicBitMix(static_cast<std::uint64_t>(cellIndexY) ^ (laneX * 0x9E3779B97F4A7C15ULL));
    return finalizeDeterministicBitMix(static_cast<std::uint64_t>(cellIndexZ) ^ (laneY * 0xBF58476D1CE4E5B9ULL));
}

[[nodiscard]] inline double extractNormalizedUnitSample(std::uint64_t hashBits, unsigned int bitShift) noexcept {
    constexpr double inverseSixteenBitSpan = 1.0 / 65'536.0;
    return static_cast<double>((hashBits >> bitShift) & 0xFFFFU) * inverseSixteenBitSpan;
}

[[nodiscard]] inline glm::dvec3 normalizeDirectionOrFallback(const glm::dvec3& vectorValue,
                                                             const glm::dvec3& fallbackUnit) noexcept {
    const double lengthSquared = glm::dot(vectorValue, vectorValue);
    if (!(lengthSquared > 1.0e-24)) {
        return fallbackUnit;
    }
    return vectorValue / std::sqrt(lengthSquared);
}

// Builds a right-handed orthonormal tangent frame (strikeUnit, upDipHorizontalUnit, radialUpUnit) anchored at an
// arbitrary spherical direction, aligning strikeUnit with preferredStrikeDirection when non-degenerate.
inline void buildRightHandedTangentBasis(const glm::dvec3& originUnitDirection,
                                         const glm::dvec3& preferredStrikeDirection, glm::dvec3& outStrikeUnit,
                                         glm::dvec3& outUpDipHorizontalUnit, glm::dvec3& outRadialUpUnit) noexcept {
    outRadialUpUnit = normalizeDirectionOrFallback(originUnitDirection, glm::dvec3{0.0, 1.0, 0.0});
    const glm::dvec3 projectedStrike =
        preferredStrikeDirection - outRadialUpUnit * glm::dot(preferredStrikeDirection, outRadialUpUnit);
    if (glm::dot(projectedStrike, projectedStrike) > 1.0e-12) {
        outStrikeUnit = glm::normalize(projectedStrike);
    } else {
        const glm::dvec3 referenceAxis =
            std::abs(outRadialUpUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
        outStrikeUnit = glm::normalize(glm::cross(referenceAxis, outRadialUpUnit));
    }
    // Right-handed check: strike x (radialUp x strike) = radialUp.
    outUpDipHorizontalUnit = glm::normalize(glm::cross(outRadialUpUnit, outStrikeUnit));
}

[[nodiscard]] inline StructuralShellSite evaluateStructuralShellSite(std::int64_t cellIndexX, std::int64_t cellIndexY,
                                                                     std::int64_t cellIndexZ,
                                                                     double latticeSpacingMeters,
                                                                     double planetRadiusMeters,
                                                                     std::uint64_t tierSeed) noexcept {
    const std::uint64_t primaryHash = hashStructuralLatticeCoordinate(cellIndexX, cellIndexY, cellIndexZ, tierSeed);
    const double jitterX =
        structuralLatticeJitterMinimum + structuralLatticeJitterSpan * extractNormalizedUnitSample(primaryHash, 0U);
    const double jitterY =
        structuralLatticeJitterMinimum + structuralLatticeJitterSpan * extractNormalizedUnitSample(primaryHash, 16U);
    const double jitterZ =
        structuralLatticeJitterMinimum + structuralLatticeJitterSpan * extractNormalizedUnitSample(primaryHash, 32U);
    const glm::dvec3 unprojectedMeters{
        (static_cast<double>(cellIndexX) + jitterX) * latticeSpacingMeters,
        (static_cast<double>(cellIndexY) + jitterY) * latticeSpacingMeters,
        (static_cast<double>(cellIndexZ) + jitterZ) * latticeSpacingMeters,
    };
    const double radialLengthMeters = glm::length(unprojectedMeters);
    const double shellBandHalfWidthMeters = latticeSpacingMeters * structuralLatticeShellHalfThicknessRatio;
    if (!(radialLengthMeters > 1.0) || std::abs(radialLengthMeters - planetRadiusMeters) > shellBandHalfWidthMeters) {
        return StructuralShellSite{};
    }
    const glm::dvec3 unitOrigin = unprojectedMeters / radialLengthMeters;
    return StructuralShellSite{
        .positionMeters = unitOrigin * planetRadiusMeters,
        .originUnitDirection = unitOrigin,
        .cellIndexX = cellIndexX,
        .cellIndexY = cellIndexY,
        .cellIndexZ = cellIndexZ,
        .deterministicHashBits = primaryHash,
        .isOnSphericalShell = true,
    };
}

// Visits the exact 3x3x3 shell-lattice neighborhood in deterministic lexicographic cell order.
template <typename SiteVisitor>
inline void visitStructuralShellNeighborhood(
    const glm::dvec3& worldShellPositionMeters, double latticeSpacingMeters, double planetRadiusMeters,
    std::uint64_t tierSeed,
    SiteVisitor&& visitor) noexcept(std::is_nothrow_invocable_v<SiteVisitor&, const StructuralShellSite&>) {
    const double inverseSpacing = 1.0 / std::max(latticeSpacingMeters, 1.0);
    const auto anchorCellX = static_cast<std::int64_t>(std::floor(worldShellPositionMeters.x * inverseSpacing));
    const auto anchorCellY = static_cast<std::int64_t>(std::floor(worldShellPositionMeters.y * inverseSpacing));
    const auto anchorCellZ = static_cast<std::int64_t>(std::floor(worldShellPositionMeters.z * inverseSpacing));
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const StructuralShellSite site =
                    evaluateStructuralShellSite(anchorCellX + offsetX, anchorCellY + offsetY, anchorCellZ + offsetZ,
                                                latticeSpacingMeters, planetRadiusMeters, tierSeed);
                if (site.isOnSphericalShell) {
                    visitor(site);
                }
            }
        }
    }
}

} // namespace derivean::engine::brittleDiscontinuity
