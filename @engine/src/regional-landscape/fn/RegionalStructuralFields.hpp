#pragma once

#include "regional-landscape/constant/RegionalLandscapeConstants.hpp"
#include "regional-landscape/fn/RegionalShellSiteCache.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::regionalLandscape {

struct RegionalStructuralEvaluation {
    double stratigraphicTiltOffsetMeters = 0.0;
    double foldAnticlineCosine = 0.0;
    double faultErodibilityMultiplier = 1.0;
    double faultFractureWeight = 0.0;
    double igneousDikeMultiplier = 1.0;
};

struct SymmetryBreakerWaveBasis {
    std::array<glm::dvec3, 6U> scaledWaveVectors{};
    std::array<double, 6U> phaseRadians{};
};

[[nodiscard]] inline SymmetryBreakerWaveBasis buildSymmetryBreakerWaveBasis(std::uint64_t planetSeed) noexcept {
    constexpr std::array<double, 6U> wavelengthsMeters{1'130.0, 1'740.0, 2'390.0, 3'170.0, 4'310.0, 5'870.0};
    constexpr double twoPi = 2.0 * std::numbers::pi;
    std::uint64_t seedState = (planetSeed != 0U ? planetSeed : defaultRegionalLandscapeSeed) ^ symmetryBreakerSeedSalt;
    SymmetryBreakerWaveBasis basis{};
    for (std::uint32_t waveIndex = 0U; waveIndex < 6U; ++waveIndex) {
        seedState = detail::mixSplitMix64(seedState);
        const double cosinePolar = 2.0 * detail::extractSixteenBitUnit(seedState, 0U) - 1.0;
        const double sinePolar = std::sqrt(std::max(0.0, 1.0 - cosinePolar * cosinePolar));
        const double azimuthRadians = twoPi * detail::extractSixteenBitUnit(seedState, 16U);
        basis.phaseRadians[waveIndex] = twoPi * detail::extractSixteenBitUnit(seedState, 32U);
        const glm::dvec3 waveDirection{sinePolar * std::cos(azimuthRadians), cosinePolar,
                                       sinePolar * std::sin(azimuthRadians)};
        basis.scaledWaveVectors[waveIndex] = (twoPi / wavelengthsMeters[waveIndex]) * waveDirection;
    }
    return basis;
}

[[nodiscard]] inline double evaluateInitialSymmetryBreakerWithBasis(const SymmetryBreakerWaveBasis& basis,
                                                                    const glm::dvec3& worldPositionMeters,
                                                                    double activityGate) noexcept {
    const double clampedGate = std::clamp(activityGate, 0.0, 1.0);
    if (!(clampedGate > 1.0e-5)) {
        return 0.0;
    }
    double rippleSum = 0.0;
    for (std::uint32_t waveIndex = 0U; waveIndex < 6U; ++waveIndex) {
        rippleSum +=
            std::sin(glm::dot(worldPositionMeters, basis.scaledWaveVectors[waveIndex]) + basis.phaseRadians[waveIndex]);
    }
    return maximumInitialSymmetryBreakerMeters * clampedGate * (rippleSum / 6.0);
}

// Tiny deterministic world-space 3D trigonometric symmetry-breaking seed (<= 0.75 m, strictly gated to sloped/active
// terrain and 0.0 m on flat playas/ocean) so FastScape rivers organically branch identically across overlapping tiles.
[[nodiscard]] inline double evaluateInitialSymmetryBreakerMeters(const glm::dvec3& unitDirection,
                                                                 double planetRadiusMeters, std::uint64_t planetSeed,
                                                                 double activityGate) noexcept {
    const SymmetryBreakerWaveBasis basis = buildSymmetryBreakerWaveBasis(planetSeed);
    return evaluateInitialSymmetryBreakerWithBasis(basis, unitDirection * planetRadiusMeters, activityGate);
}

// Evaluates global world-space C^2-continuous differential rock erodibility and folded stratigraphic bedding tilt
// (fault damage zones, tilted sedimentary beds, and sparse hard igneous dikes/necks) directly from authoritative L6
// strike, brittle damage, fold dip, and volcanic/rift fields. Zero seeded elevation stamps are produced here.
[[nodiscard]] inline RegionalStructuralEvaluation evaluateRegionalStructuralFields(
    const glm::dvec3& worldPositionMeters, const glm::dvec3& strikeUnit, const glm::dvec3& crossStrikeUnit,
    const RegionalTileShellSiteCache& faultCache, const RegionalTileShellSiteCache& foldCache,
    const RegionalTileShellSiteCache& dikeCache, double brittleDamage, double strikeCoherence, double foldDipRadians,
    double volcanicRiftGate) noexcept {
    RegionalStructuralEvaluation evaluation{};
    constexpr double twoPi = 2.0 * std::numbers::pi;

    if (brittleDamage > 0.15 && strikeCoherence > 0.20) {
        const double faultGate = detail::regionalSmoothStep(0.15, 0.55, brittleDamage) *
                                 detail::regionalSmoothStep(0.20, 0.65, strikeCoherence);
        const double maximumDistanceSquared = faultSupportRadiusMeters * faultSupportRadiusMeters;
        double maximumFaultWeight = 0.0;
        faultCache.visitNeighborhood(worldPositionMeters, [&](const glm::dvec3& sitePosition,
                                                              std::uint64_t siteHash) noexcept {
            const glm::dvec3 offset = worldPositionMeters - sitePosition;
            const double distanceSquared = glm::dot(offset, offset);
            if (distanceSquared >= maximumDistanceSquared) {
                return;
            }
            const double crossDistance = std::abs(glm::dot(offset, crossStrikeUnit));
            const double alongDistance = std::abs(glm::dot(offset, strikeUnit));
            const double crossSupportHalfWidth =
                faultDamageHalfWidthMeters * 2.6 * (0.85 + 0.30 * detail::extractSixteenBitUnit(siteHash, 48U));
            if (crossDistance < crossSupportHalfWidth && alongDistance < faultAlongStrikeHalfLengthMeters) {
                const double radialEnvelope =
                    detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / faultSupportRadiusMeters);
                const double crossProfile = detail::evaluateCompactQuinticWeight(crossDistance / crossSupportHalfWidth);
                const double alongProfile =
                    detail::evaluateCompactQuinticWeight(alongDistance / faultAlongStrikeHalfLengthMeters);
                maximumFaultWeight = std::max(maximumFaultWeight, radialEnvelope * crossProfile * alongProfile);
            }
        });
        evaluation.faultFractureWeight = std::clamp(faultGate * maximumFaultWeight, 0.0, 1.0);
        evaluation.faultErodibilityMultiplier =
            1.0 + (maximumFaultErodibilityMultiplier - 1.0) * evaluation.faultFractureWeight;
    }

    const bool evaluateFoldField = (brittleDamage > 0.12 || foldDipRadians > 1.0e-3) && strikeCoherence > 0.15;
    if (evaluateFoldField) {
        const double foldAmplitudeMeters =
            foldDipRadians > 1.0e-3
                ? ((foldStratigraphicWavelengthMeters / twoPi) * std::tan(std::max(0.0, foldDipRadians)))
                : 0.0;
        const double baseWaveNumber = twoPi / foldStratigraphicWavelengthMeters;
        // Orogenic thrust-ridge & imbricate uplift partitioning (~7.2 km main ridges + ~3.5 km imbricate spurs,
        // well above 2x structural Nyquist ~1.95 km) driving world-space continuous valley/ridge relief without
        // seeded initial elevation stamps.
        const double thrustRidgeWaveNumber = twoPi / 7'200.0;
        const double imbricateSpurWaveNumber = twoPi / 3'500.0;
        const double maximumDistanceSquared = foldHingeSupportRadiusMeters * foldHingeSupportRadiusMeters;
        double weightedCosineSum = 0.0;
        double weightedThrustRidgeSum = 0.0;
        double weightedImbricateSpurSum = 0.0;
        double weightSquaredSum = 0.0;
        foldCache.visitNeighborhood(
            worldPositionMeters, [&](const glm::dvec3& sitePosition, std::uint64_t siteHash) noexcept {
                const glm::dvec3 offset = worldPositionMeters - sitePosition;
                const double distanceSquared = glm::dot(offset, offset);
                if (distanceSquared >= maximumDistanceSquared) {
                    return;
                }
                const double kernelWeight =
                    detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / foldHingeSupportRadiusMeters);
                const double crossDistance = glm::dot(offset, crossStrikeUnit);
                // Strictly even cosines in crossDistance preserve exact 180-degree nematic strike-flip invariance
                // while deterministic per-site sign keeps imbricate spurs uncorrelated with main thrust ridges.
                const double siteSign = detail::extractSixteenBitUnit(siteHash, 16U) < 0.5 ? -1.0 : 1.0;
                weightedCosineSum += kernelWeight * std::cos(baseWaveNumber * crossDistance);
                weightedThrustRidgeSum += kernelWeight * std::cos(thrustRidgeWaveNumber * crossDistance);
                weightedImbricateSpurSum += kernelWeight * siteSign * std::cos(imbricateSpurWaveNumber * crossDistance);
                weightSquaredSum += kernelWeight * kernelWeight;
            });
        if (weightSquaredSum > 0.0) {
            constexpr double foldNormalizationRegularization = 0.0625;
            const double inverseNorm = 1.0 / std::sqrt(weightSquaredSum + foldNormalizationRegularization);
            const double normalizedCosine = std::clamp(weightedCosineSum * inverseNorm, -1.0, 1.0);
            const double normalizedThrustRidge = std::clamp(weightedThrustRidgeSum * inverseNorm, -1.0, 1.0);
            const double normalizedImbricateSpur = std::clamp(weightedImbricateSpurSum * inverseNorm, -1.0, 1.0);
            evaluation.stratigraphicTiltOffsetMeters = foldAmplitudeMeters * normalizedCosine;
            const double foldUpliftPartitionGate = detail::regionalSmoothStep(0.12, 0.55, brittleDamage) *
                                                   detail::regionalSmoothStep(0.15, 0.55, strikeCoherence);
            evaluation.foldAnticlineCosine =
                foldUpliftPartitionGate *
                std::clamp(0.75 * normalizedThrustRidge + 0.65 * normalizedImbricateSpur, -1.0, 1.0);
        }
    }

    if (volcanicRiftGate > 0.05) {
        const double maximumDistanceSquared = igneousDikeSupportRadiusMeters * igneousDikeSupportRadiusMeters;
        double maximumIntrusionWeight = 0.0;
        dikeCache.visitNeighborhood(worldPositionMeters, [&](const glm::dvec3& sitePosition,
                                                             std::uint64_t siteHash) noexcept {
            if (detail::extractSixteenBitUnit(siteHash, 48U) > 0.28) {
                return;
            }
            const glm::dvec3 offset = worldPositionMeters - sitePosition;
            const double distanceSquared = glm::dot(offset, offset);
            if (distanceSquared >= maximumDistanceSquared) {
                return;
            }
            const double distanceMeters = std::sqrt(distanceSquared);
            const double radialEnvelope =
                detail::evaluateCompactQuinticWeight(distanceMeters / igneousDikeSupportRadiusMeters);
            const double neckWeight = detail::evaluateCompactQuinticWeight(distanceMeters / igneousNeckRadiusMeters);
            const double dikeWeight = radialEnvelope *
                                      detail::evaluateCompactQuinticWeight(std::abs(glm::dot(offset, crossStrikeUnit)) /
                                                                           igneousDikeHalfWidthMeters) *
                                      detail::evaluateCompactQuinticWeight(std::abs(glm::dot(offset, strikeUnit)) /
                                                                           igneousDikeAlongStrikeHalfLengthMeters);
            maximumIntrusionWeight = std::max(maximumIntrusionWeight, std::max(neckWeight, dikeWeight));
        });
        const double effectiveIntrusion = std::clamp(volcanicRiftGate * maximumIntrusionWeight, 0.0, 1.0);
        evaluation.igneousDikeMultiplier = 1.0 - (1.0 - igneousIntrusionErodibilityMultiplier) * effectiveIntrusion;
    }
    return evaluation;
}

} // namespace derivean::engine::regionalLandscape
