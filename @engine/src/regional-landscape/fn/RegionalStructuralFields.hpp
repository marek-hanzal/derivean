#pragma once

#include "fast-mathematics/fn/FastSineCosine.hpp"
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
        const auto azimuthPair = fastMathematics::evaluateFastSineCosine(azimuthRadians);
        const glm::dvec3 waveDirection{sinePolar * azimuthPair.cosine, cosinePolar, sinePolar * azimuthPair.sine};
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
    std::array<double, 6U> wavePhasesRadians{};
    std::array<double, 6U> waveSines{};
    for (std::uint32_t waveIndex = 0U; waveIndex < 6U; ++waveIndex) {
        wavePhasesRadians[waveIndex] =
            glm::dot(worldPositionMeters, basis.scaledWaveVectors[waveIndex]) + basis.phaseRadians[waveIndex];
    }
    fastMathematics::evaluateFastSineCosineBatch(wavePhasesRadians.data(), waveSines.data(), nullptr,
                                                 wavePhasesRadians.size());
    double rippleSum = 0.0;
    for (const double waveSine : waveSines) {
        rippleSum += waveSine;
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
        faultCache.visitNeighborhoodSites(worldPositionMeters, [&](const CachedShellLatticeSite& site) noexcept {
            const glm::dvec3 offset = worldPositionMeters - site.positionMeters;
            const double distanceSquared = glm::dot(offset, offset);
            if (distanceSquared >= maximumDistanceSquared) {
                return;
            }
            const double crossDistance = std::abs(glm::dot(offset, crossStrikeUnit));
            const double alongDistance = std::abs(glm::dot(offset, strikeUnit));
            if (crossDistance < site.faultCrossSupportHalfWidthMeters &&
                alongDistance < faultAlongStrikeHalfLengthMeters) {
                const double radialEnvelope =
                    detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / faultSupportRadiusMeters);
                const double crossProfile =
                    detail::evaluateCompactQuinticWeight(crossDistance / site.faultCrossSupportHalfWidthMeters);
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
        const double maximumDistanceSquared = foldHingeSupportRadiusMeters * foldHingeSupportRadiusMeters;
        const double strikeDispersionScaleRadians = 0.24 * (1.0 - 0.45 * std::clamp(strikeCoherence, 0.0, 1.0));
        double weightedTiltSum = 0.0;
        double tiltWeightSquaredSum = 0.0;
        double weightedThrustRidgeSum = 0.0;
        double thrustWeightSquaredSum = 0.0;
        foldCache.visitNeighborhoodSites(worldPositionMeters, [&](const CachedShellLatticeSite& site) noexcept {
            const glm::dvec3 offset = worldPositionMeters - site.positionMeters;
            const double distanceSquared = glm::dot(offset, offset);
            if (distanceSquared >= maximumDistanceSquared) {
                return;
            }
            const double radialWeight =
                detail::evaluateCompactQuinticWeight(std::sqrt(distanceSquared) / foldHingeSupportRadiusMeters);
            const double strikeAngleRadians = site.foldStrikeDispersionSignedUnit * strikeDispersionScaleRadians;
            const auto strikeAnglePair = fastMathematics::evaluateFastSineCosine(strikeAngleRadians);
            const double cosineAngle = strikeAnglePair.cosine;
            const double sineAngle = strikeAnglePair.sine;
            const double alongRaw = glm::dot(offset, strikeUnit);
            const double crossRaw = glm::dot(offset, crossStrikeUnit);
            const double rotatedAlong = alongRaw * cosineAngle + crossRaw * sineAngle;
            const double rotatedCross = -alongRaw * sineAngle + crossRaw * cosineAngle;
            const double normalizedAlong = rotatedAlong / site.foldAlongHalfLengthMeters;
            const double alongTaper = detail::evaluateCompactQuinticWeight(std::abs(normalizedAlong));
            if (!(alongTaper > 0.0)) {
                return;
            }
            // Cubic S-curve relay bend is strictly odd under 180-degree nematic strike flip
            // (strike, cross) -> (-strike, -cross), keeping |curvedCross| and cos(k * curvedCross) exactly even.
            const double curvedCross = rotatedCross + site.foldCubicRelayCurvature * site.foldAlongHalfLengthMeters *
                                                          (normalizedAlong * normalizedAlong * normalizedAlong);
            const double crossTaper =
                detail::evaluateCompactQuinticWeight(std::abs(curvedCross) / site.foldCrossHalfWidthMeters);

            const double tiltWeight = radialWeight * alongTaper;
            weightedTiltSum +=
                tiltWeight * site.foldSegmentSign * fastMathematics::evaluateFastCosine(baseWaveNumber * curvedCross);
            tiltWeightSquaredSum += tiltWeight * tiltWeight;
            if (crossTaper > 0.0) {
                const double ridgeWeight = tiltWeight * crossTaper;
                weightedThrustRidgeSum += ridgeWeight * site.foldSegmentSign *
                                          fastMathematics::evaluateFastCosine(site.foldSegmentWaveNumber * curvedCross);
                thrustWeightSquaredSum += ridgeWeight * ridgeWeight;
            }
        });
        // Space-filling multi-scale 3D anastomosing background modulation prevents bald circular holes between
        // shell-lattice cells while preserving exact C^infinity continuity and 180-degree nematic strike-flip parity.
        constexpr std::array<glm::dvec3, 4U> backgroundWaveVectors{{
            {twoPi / 12'300.0 * 0.72, twoPi / 12'300.0 * -0.49, twoPi / 12'300.0 * 0.49},
            {twoPi / 18'700.0 * -0.41, twoPi / 18'700.0 * 0.80, twoPi / 18'700.0 * 0.44},
            {twoPi / 25'100.0 * 0.35, twoPi / 25'100.0 * 0.37, twoPi / 25'100.0 * -0.86},
            {twoPi / 33'400.0 * -0.81, twoPi / 33'400.0 * -0.46, twoPi / 33'400.0 * -0.36},
        }};
        const std::array<double, 4U> backgroundPhases{
            glm::dot(worldPositionMeters, backgroundWaveVectors[0U]),
            glm::dot(worldPositionMeters, backgroundWaveVectors[1U]),
            glm::dot(worldPositionMeters, backgroundWaveVectors[2U]),
            glm::dot(worldPositionMeters, backgroundWaveVectors[3U]),
        };
        std::array<double, 4U> backgroundCosines{};
        fastMathematics::evaluateFastSineCosineBatch(backgroundPhases.data(), nullptr, backgroundCosines.data(),
                                                     backgroundPhases.size());
        const double backgroundFabric =
            0.25 * (backgroundCosines[0U] + backgroundCosines[1U] + backgroundCosines[2U] + backgroundCosines[3U]);

        constexpr double foldNormalizationRegularization = 0.02;
        const double normalizedTilt =
            tiltWeightSquaredSum > 0.0
                ? std::clamp(weightedTiltSum / std::sqrt(tiltWeightSquaredSum + foldNormalizationRegularization), -1.0,
                             1.0)
                : 0.0;
        const double normalizedEnEchelonRidge =
            thrustWeightSquaredSum > 0.0
                ? std::clamp(weightedThrustRidgeSum /
                                 std::sqrt(thrustWeightSquaredSum + foldNormalizationRegularization),
                             -1.0, 1.0)
                : 0.0;
        evaluation.stratigraphicTiltOffsetMeters =
            foldAmplitudeMeters * (0.78 * normalizedTilt + 0.22 * backgroundFabric);
        const double foldUpliftPartitionGate = detail::regionalSmoothStep(0.12, 0.55, brittleDamage) *
                                               detail::regionalSmoothStep(0.15, 0.55, strikeCoherence);
        evaluation.foldAnticlineCosine =
            foldUpliftPartitionGate * std::clamp(0.72 * normalizedEnEchelonRidge + 0.32 * backgroundFabric, -1.0, 1.0);
    }

    if (volcanicRiftGate > 0.05) {
        const double maximumDistanceSquared = igneousDikeSupportRadiusMeters * igneousDikeSupportRadiusMeters;
        double maximumIntrusionWeight = 0.0;
        dikeCache.visitNeighborhoodSites(worldPositionMeters, [&](const CachedShellLatticeSite& site) noexcept {
            if (!site.dikeActive) {
                return;
            }
            const glm::dvec3 offset = worldPositionMeters - site.positionMeters;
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
