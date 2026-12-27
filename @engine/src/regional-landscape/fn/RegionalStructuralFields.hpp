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
    double initialStructuralReliefMeters = 0.0;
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

namespace detail {

// Single-crest doubly-plunging zero-mean asymmetric thrust massif / spur profile (non-periodic Ricker ridge flanked by
// two synclinal troughs, rotated obliquely by a nematic-invariant per-site azimuth delta).
[[nodiscard]] inline double evaluateDoublyPlungingMassifContribution(
    const glm::dvec3& offset, const glm::dvec3& strikeUnit, const glm::dvec3& crossStrikeUnit, std::uint64_t siteHash,
    double asymmetry, double maxRotationRadians, double minimumHalfWidthMeters, double halfWidthSpanMeters,
    double minimumElongation, double elongationSpan, double& weightSquaredOut) noexcept {
    const double deltaAngle = (2.0 * extractSixteenBitUnit(siteHash, 0U) - 1.0) * maxRotationRadians;
    const double cosAngle = std::cos(deltaAngle);
    const double sinAngle = std::sin(deltaAngle);
    const double rawCross = glm::dot(offset, crossStrikeUnit);
    const double rawAlong = glm::dot(offset, strikeUnit);
    const double localCross = cosAngle * rawCross - sinAngle * rawAlong;
    const double localAlong = sinAngle * rawCross + cosAngle * rawAlong;

    const double halfWidth = minimumHalfWidthMeters + halfWidthSpanMeters * extractSixteenBitUnit(siteHash, 16U);
    const double halfLength = halfWidth * (minimumElongation + elongationSpan * extractSixteenBitUnit(siteHash, 32U));
    const double normalizedCross = localCross / halfWidth;
    const double normalizedAlong = localAlong / halfLength;
    const double radialDistance = std::hypot(normalizedCross, normalizedAlong);
    if (radialDistance >= 1.0) {
        weightSquaredOut = 0.0;
        return 0.0;
    }
    const double envelopeWeight = evaluateCompactQuinticWeight(radialDistance);
    constexpr double gaussianBeta = 2.6;
    const double crossSquared = normalizedCross * normalizedCross;
    const double gaussian = std::exp(-gaussianBeta * crossSquared);
    const double ridgeProfile = (1.0 - 2.0 * gaussianBeta * crossSquared) * gaussian;
    const double asymmetricScarp = asymmetry * normalizedCross * gaussian;
    const double polaritySign = extractSixteenBitUnit(siteHash, 48U) < 0.42 ? -1.0 : 1.0;
    weightSquaredOut = envelopeWeight * envelopeWeight;
    return envelopeWeight * polaritySign * (ridgeProfile + asymmetricScarp);
}

} // namespace detail

// Evaluates global world-space nematic-invariant folded strata tilt, non-periodic doubly-plunging en-echelon thrust
// massifs and oblique spurs, strike-aligned fault-valley troughs, and sparse hard igneous dikes/necks directly from
// authoritative L6 strike, scarp polarity, brittle damage, convergence, and volcanism fields.
[[nodiscard]] inline RegionalStructuralEvaluation evaluateRegionalStructuralFields(
    const glm::dvec3& worldPositionMeters, const glm::dvec3& strikeUnit, const glm::dvec3& crossStrikeUnit,
    const RegionalTileShellSiteCache& faultCache, const RegionalTileShellSiteCache& foldCache,
    const RegionalTileShellSiteCache& dikeCache, double brittleDamage, double strikeCoherence, double foldDipRadians,
    double scarpPolarityCrossStrike, double orogenicStructuralGate, double volcanicRiftGate) noexcept {
    RegionalStructuralEvaluation evaluation{};
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const double clampedStructuralGate = std::clamp(orogenicStructuralGate, 0.0, 1.0);
    const double asymmetry = 0.55 * std::clamp(scarpPolarityCrossStrike, -1.0, 1.0);
    const double coherenceGate = 0.40 + 0.60 * detail::regionalSmoothStep(0.10, 0.55, strikeCoherence);
    const bool evaluateFaultZone = brittleDamage > 0.15 && strikeCoherence > 0.20;
    const bool evaluateSecondarySpurs = clampedStructuralGate > 1.0e-4;
    if (evaluateFaultZone || evaluateSecondarySpurs) {
        const double faultGate = evaluateFaultZone ? (detail::regionalSmoothStep(0.15, 0.55, brittleDamage) *
                                                      detail::regionalSmoothStep(0.20, 0.65, strikeCoherence))
                                                   : 0.0;
        const double maximumDistanceSquared = faultSupportRadiusMeters * faultSupportRadiusMeters;
        double maximumFaultWeight = 0.0;
        double weightedSpurSum = 0.0;
        double spurWeightSquaredSum = 0.0;
        faultCache.visitNeighborhood(worldPositionMeters, [&](const glm::dvec3& sitePosition,
                                                              std::uint64_t siteHash) noexcept {
            const glm::dvec3 offset = worldPositionMeters - sitePosition;
            if (glm::dot(offset, offset) >= maximumDistanceSquared) {
                return;
            }
            if (evaluateFaultZone) {
                const double crossDistance = std::abs(glm::dot(offset, crossStrikeUnit));
                const double alongDistance = std::abs(glm::dot(offset, strikeUnit));
                const double halfWidth =
                    faultDamageHalfWidthMeters * (0.85 + 0.30 * detail::extractSixteenBitUnit(siteHash, 48U));
                if (crossDistance < halfWidth * 2.6 && alongDistance < faultAlongStrikeHalfLengthMeters) {
                    const double crossProfile =
                        std::exp(-0.5 * (crossDistance / halfWidth) * (crossDistance / halfWidth));
                    const double alongProfile =
                        detail::evaluateCompactQuinticWeight(alongDistance / faultAlongStrikeHalfLengthMeters);
                    maximumFaultWeight = std::max(maximumFaultWeight, crossProfile * alongProfile);
                }
            }
            if (evaluateSecondarySpurs) {
                double weightSquared = 0.0;
                weightedSpurSum += detail::evaluateDoublyPlungingMassifContribution(offset, strikeUnit, crossStrikeUnit,
                                                                                    siteHash, asymmetry, 0.72, 2'100.0,
                                                                                    1'600.0, 1.5, 1.4, weightSquared);
                spurWeightSquaredSum += weightSquared;
            }
        });
        if (evaluateFaultZone) {
            evaluation.faultFractureWeight = std::clamp(faultGate * maximumFaultWeight, 0.0, 1.0);
            evaluation.faultErodibilityMultiplier =
                1.0 + (maximumFaultErodibilityMultiplier - 1.0) * evaluation.faultFractureWeight;
            evaluation.initialStructuralReliefMeters -=
                maximumFaultTroughDepthMeters * clampedStructuralGate * evaluation.faultFractureWeight;
        }
        if (evaluateSecondarySpurs && spurWeightSquaredSum > 1.0e-6) {
            const double normalizedSpur = std::clamp(weightedSpurSum / std::sqrt(spurWeightSquaredSum), -1.35, 1.35);
            evaluation.initialStructuralReliefMeters +=
                maximumSecondarySpurReliefMeters * clampedStructuralGate * coherenceGate * normalizedSpur;
        }
    }

    const bool evaluateFoldStrata = foldDipRadians > 1.0e-3 && strikeCoherence > 0.15;
    const bool evaluateFoldRelief = clampedStructuralGate > 1.0e-4;
    if (evaluateFoldStrata || evaluateFoldRelief) {
        const double foldAmplitudeMeters =
            (foldStratigraphicWavelengthMeters / twoPi) * std::tan(std::max(0.0, foldDipRadians));
        const double baseWaveNumber = twoPi / foldStratigraphicWavelengthMeters;
        const double maximumDistanceSquared = foldHingeSupportRadiusMeters * foldHingeSupportRadiusMeters;
        double weightedCosineSum = 0.0;
        double weightedReliefSum = 0.0;
        double weightSquaredSum = 0.0;
        double reliefWeightSquaredSum = 0.0;
        foldCache.visitNeighborhood(
            worldPositionMeters, [&](const glm::dvec3& sitePosition, std::uint64_t siteHash) noexcept {
                const glm::dvec3 offset = worldPositionMeters - sitePosition;
                const double distanceSquared = glm::dot(offset, offset);
                if (distanceSquared >= maximumDistanceSquared) {
                    return;
                }
                if (evaluateFoldStrata) {
                    const double kernelWeight =
                        detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / foldHingeSupportRadiusMeters);
                    weightedCosineSum += kernelWeight * std::cos(baseWaveNumber * glm::dot(offset, crossStrikeUnit));
                    weightSquaredSum += kernelWeight * kernelWeight;
                }
                if (evaluateFoldRelief) {
                    double weightSquared = 0.0;
                    weightedReliefSum += detail::evaluateDoublyPlungingMassifContribution(
                        offset, strikeUnit, crossStrikeUnit, siteHash, asymmetry, 0.48, 5'200.0, 3'400.0, 1.7, 1.4,
                        weightSquared);
                    reliefWeightSquaredSum += weightSquared;
                }
            });
        if (evaluateFoldStrata && weightSquaredSum > 1.0e-6) {
            evaluation.stratigraphicTiltOffsetMeters =
                foldAmplitudeMeters * std::clamp(weightedCosineSum / std::sqrt(weightSquaredSum), -1.0, 1.0);
        }
        if (evaluateFoldRelief && reliefWeightSquaredSum > 1.0e-6) {
            const double normalizedFoldRelief =
                std::clamp(weightedReliefSum / std::sqrt(reliefWeightSquaredSum), -1.35, 1.35);
            evaluation.initialStructuralReliefMeters +=
                maximumOrogenicFoldReliefMeters * clampedStructuralGate * coherenceGate * normalizedFoldRelief;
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
            const double neckWeight =
                detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / igneousNeckRadiusMeters);
            const double dikeWeight = detail::evaluateCompactQuinticWeight(std::abs(glm::dot(offset, crossStrikeUnit)) /
                                                                           igneousDikeHalfWidthMeters) *
                                      detail::evaluateCompactQuinticWeight(std::abs(glm::dot(offset, strikeUnit)) /
                                                                           (0.65 * faultAlongStrikeHalfLengthMeters));
            maximumIntrusionWeight = std::max(maximumIntrusionWeight, std::max(neckWeight, dikeWeight));
        });
        const double effectiveIntrusion = std::clamp(volcanicRiftGate * maximumIntrusionWeight, 0.0, 1.0);
        evaluation.igneousDikeMultiplier = 1.0 - (1.0 - igneousIntrusionErodibilityMultiplier) * effectiveIntrusion;
        evaluation.initialStructuralReliefMeters +=
            maximumIgneousDikeReliefMeters * (0.25 + 0.75 * clampedStructuralGate) * effectiveIntrusion;
    }
    return evaluation;
}

} // namespace derivean::engine::regionalLandscape
