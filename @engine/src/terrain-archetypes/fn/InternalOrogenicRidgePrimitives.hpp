#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalArchetypeNoiseGradient.hpp"
#include "terrain-archetypes/fn/InternalElevationAboveSeaLevel.hpp"
#include "terrain-archetypes/fn/InternalOrogenicPlanetaryBasis.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicScalarDerivativeSample {
    double value = 0.0;
    double derivative = 0.0;
};

struct OrogenicRidgedGradientSample {
    double value = 0.0;
    core::Vector3Double gradientPerMeter{};
};

struct OrogenicFoldSpineGradientSample {
    double foldSpineFraction = 0.0;
    double regionalEnvelopeMeters = 0.0;
    core::Vector3Double tangentGradientPerMeter{};
};

// Analytical C1 asymmetric alpine arete profile and derivative with respect to wrapped phase [0, 1].
[[nodiscard]] inline OrogenicScalarDerivativeSample evaluateAsymmetricAreteProfileWithDerivative(
    double wrappedPhase, double steepScarpFraction, double concavityExponent) noexcept {
    constexpr double crestRoundingRadius = 0.016;
    const bool onSteepScarp = wrappedPhase < steepScarpFraction;
    const double rawDistance = onSteepScarp ? ((steepScarpFraction - wrappedPhase) / steepScarpFraction)
                                            : ((wrappedPhase - steepScarpFraction) / (1.0 - steepScarpFraction));
    const double rawDistanceDerivative =
        onSteepScarp ? (-1.0 / steepScarpFraction) : (1.0 / (1.0 - steepScarpFraction));
    const double normalizedRounding = std::sqrt(1.0 + crestRoundingRadius * crestRoundingRadius) - crestRoundingRadius;
    const double rootTerm = std::sqrt(rawDistance * rawDistance + crestRoundingRadius * crestRoundingRadius);
    const double smoothedDistance = (rootTerm - crestRoundingRadius) / normalizedRounding;
    const double baseTerm = std::clamp(1.0 - smoothedDistance, 0.0, 1.0);
    const double value = std::pow(baseTerm, concavityExponent);
    double derivative = 0.0;
    if (baseTerm > 1.0e-9 && rootTerm > 1.0e-12) {
        const double smoothedDistanceDerivative = (rawDistance / rootTerm) * rawDistanceDerivative / normalizedRounding;
        derivative = -concavityExponent * std::pow(baseTerm, concavityExponent - 1.0) * smoothedDistanceDerivative;
    }
    return OrogenicScalarDerivativeSample{.value = value, .derivative = derivative};
}

// Single-pass C1 ridged multifractal octave and exact 3D analytical spatial gradient (Musgrave et al. 1989;
// de Carpentier & Bidarra 2009; docs/credits.md).
[[nodiscard]] inline OrogenicRidgedGradientSample evaluateSharpRidgedOctaveWithGradient(
    const core::Vector3Double& positionMeters, const OrogenicPlanetaryAxisFrame& frame, double scaleMeters,
    double sharpeningExponent, std::uint64_t seed) noexcept {
    constexpr double crestRounding = 0.022;
    const core::Vector3Double rotatedPosition = rotatePositionIntoAxisFrame(positionMeters, frame);
    const SmoothLatticeNoiseGradientSample noiseSample =
        evaluateSmoothLatticeNoiseSignedWithGradient(rotatedPosition, scaleMeters, seed);
    const double normalizedRounding = std::sqrt(1.0 + crestRounding * crestRounding) - crestRounding;
    const double rootTerm = std::sqrt(noiseSample.value * noiseSample.value + crestRounding * crestRounding);
    const double smoothedAbsolute = (rootTerm - crestRounding) / normalizedRounding;
    const double baseTerm = std::clamp(1.0 - smoothedAbsolute, 0.0, 1.0);
    const double value = std::pow(baseTerm, sharpeningExponent);

    core::Vector3Double worldGradient{};
    if (baseTerm > 1.0e-9 && rootTerm > 1.0e-12) {
        const double derivativeValue = -sharpeningExponent * std::pow(baseTerm, sharpeningExponent - 1.0) *
                                       (noiseSample.value / (normalizedRounding * rootTerm));
        worldGradient = core::scaleVector(
            core::addVectors(
                core::addVectors(core::scaleVector(frame.crossRidgeAxis, noiseSample.gradientPerMeter.coordinateX),
                                 core::scaleVector(frame.alongAxisOne, noiseSample.gradientPerMeter.coordinateY)),
                core::scaleVector(frame.alongAxisTwo, noiseSample.gradientPerMeter.coordinateZ)),
            derivativeValue);
    }
    return OrogenicRidgedGradientSample{.value = value, .gradientPerMeter = worldGradient};
}

// Asymmetric domain-warped continental thrust-sheet fold belt aligned smoothly with tectonicStrikeWorldUnit,
// returning both the ridge profile and its analytical spherical tangent gradient for fall-line gully carving.
[[nodiscard]] inline OrogenicFoldSpineGradientSample evaluateOrogenicFoldSpineWithGradient(
    const core::Vector3Double& unitDirection, double planetRadiusMeters, double vigor, double warpPrimaryX,
    double warpDetailY, const std::array<OrogenicPlanetaryAxisFrame, 6U>& frames,
    const std::array<double, 6U>& axisWeights) noexcept {
    constexpr double twoPi = 2.0 * std::numbers::pi;
    constexpr double primaryWavelengthMeters = 3'600.0;
    constexpr double steepScarpFraction = 0.28;
    OrogenicFoldSpineGradientSample output{};
    for (std::size_t frameIndex = 0U; frameIndex < 6U; ++frameIndex) {
        const double weight = axisWeights[frameIndex];
        if (!(weight > 1.0e-4)) {
            continue;
        }
        const OrogenicPlanetaryAxisFrame& frame = frames[frameIndex];
        const double crossProjection =
            std::clamp(core::computeDotProduct(unitDirection, frame.crossRidgeAxis), -1.0, 1.0);
        const double crossMeters = planetRadiusMeters * std::asin(crossProjection);
        const double meanderMeters = 860.0 * warpPrimaryX + 280.0 * warpDetailY;
        const double foldPhase = wrapUnitIntervalPhase((crossMeters + meanderMeters) / primaryWavelengthMeters);
        const OrogenicScalarDerivativeSample areteSample =
            evaluateAsymmetricAreteProfileWithDerivative(foldPhase, steepScarpFraction, 1.62);
        output.foldSpineFraction += weight * areteSample.value;
        output.regionalEnvelopeMeters +=
            weight * 240.0 * vigor * std::sin(twoPi * (crossMeters / 11'500.0) + frame.phaseOffsetZero);
        const double inverseCosine = 1.0 / std::sqrt(std::max(1.0 - crossProjection * crossProjection, 1.0e-4));
        const core::Vector3Double crossTangent =
            core::subtractVectors(frame.crossRidgeAxis, core::scaleVector(unitDirection, crossProjection));
        output.tangentGradientPerMeter = core::addVectors(
            output.tangentGradientPerMeter,
            core::scaleVector(crossTangent,
                              weight * (areteSample.derivative / primaryWavelengthMeters) * inverseCosine));
    }
    return output;
}

struct OrogenicDomainWarpSample {
    core::Vector3Double warpedSurfaceMeters{};
    double warpPrimaryX = 0.0;
    double warpDetailX = 0.0;
    double warpDetailY = 0.0;
    double warpDetailZ = 0.0;
};

[[nodiscard]] inline double computeOrogenicReliefVigor(const WorldArchetypeContext& worldContext) noexcept {
    const double elevationVigor =
        evaluateHermiteSmoothStep(550.0, 2'200.0, computeElevationAboveSeaLevelMeters(worldContext));
    const double crustalVigor = evaluateHermiteSmoothStep(
        32'000.0, 48'000.0, sanitizeNonNegativeDouble(worldContext.crustalTotalThicknessMeters));
    const double deformationVigor =
        std::max(evaluateHermiteSmoothStep(0.08, 0.45, sanitizeClampedUnitDouble(worldContext.brittleDamage)),
                 evaluateHermiteSmoothStep(0.01, 0.08, sanitizeNonNegativeDouble(worldContext.localSlopeGradient)));
    return std::clamp(0.35 + 0.65 * std::max(elevationVigor, 0.55 * crustalVigor + 0.45 * deformationVigor), 0.35, 1.0);
}

[[nodiscard]] inline OrogenicDomainWarpSample evaluateOrogenicDomainWarp(const core::Vector3Double& sphereSurfaceMeters,
                                                                         std::uint64_t planetSeed) noexcept {
    const double warpPrimaryX =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, planetSeed ^ 0x5741525031ULL);
    const double warpPrimaryY =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, planetSeed ^ 0x5741525032ULL);
    const double warpPrimaryZ =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 3'800.0, planetSeed ^ 0x5741525033ULL);
    const double warpDetailX =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, planetSeed ^ 0x5741525034ULL);
    const double warpDetailY =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, planetSeed ^ 0x5741525035ULL);
    const double warpDetailZ =
        evaluateSmoothLatticeNoiseSigned(sphereSurfaceMeters, 1'150.0, planetSeed ^ 0x5741525036ULL);
    return OrogenicDomainWarpSample{
        .warpedSurfaceMeters =
            {
                sphereSurfaceMeters.coordinateX + 640.0 * warpPrimaryX + 190.0 * warpDetailX,
                sphereSurfaceMeters.coordinateY + 640.0 * warpPrimaryY + 190.0 * warpDetailY,
                sphereSurfaceMeters.coordinateZ + 640.0 * warpPrimaryZ + 190.0 * warpDetailZ,
            },
        .warpPrimaryX = warpPrimaryX,
        .warpDetailX = warpDetailX,
        .warpDetailY = warpDetailY,
        .warpDetailZ = warpDetailZ,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
