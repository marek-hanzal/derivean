#pragma once

#include "surface-relief/constant/TectonicLandformConstants.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/TectonicLandformSample.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Continuous physical input state for resolution-independent 3D tectonic mountain, fold-and-thrust, extensional rift,
// fault-scarp, and continental-shield relief evaluation. Deliberately excludes any mesh or filter width so every level
// of detail, clipmap ring, collision tile, and authoritative elevation query evaluates bit-identical terrain elevation.
struct TectonicLandformQuery {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double macroElevationMeters = 0.0;
    double elevationAboveWaterMeters = 1.0e6;
    double surfaceTemperatureKelvin = 288.0;
    double liquidMassFraction = 0.0;
    SurfaceProcessPointSample processSample{};
    double crustalThicknessMeters = 7'000.0;
    double deviatoricShearRatePerSecond = 0.0;
    double principalStrikeEast = 1.0;
    double principalStrikeNorth = 0.0;
    double principalStrikeCoherence = 1.0;
    double scarpPolarityCrossStrike = 0.0;
    double topographicGradientEast = 0.0;
    double topographicGradientNorth = 0.0;
};

namespace detail {

struct NoiseValueAndGradient {
    double value = 0.0;
    glm::dvec3 gradientPerMeter{0.0, 0.0, 0.0};
};

struct ScalarTangentGradient {
    double value = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
};

// Rebase-invariant register-passed C2 3D quintic gradient noise with exact double value and analytical 3D gradient
// (Perlin 2002; docs/credits.md).
[[nodiscard]] inline NoiseValueAndGradient evaluateQuinticNoiseWithGradient(double coordinateX, double coordinateY,
                                                                            double coordinateZ,
                                                                            double inverseWavelengthMeters,
                                                                            std::uint64_t seedSalt) noexcept {
    const double scaledX = coordinateX * inverseWavelengthMeters;
    const double scaledY = coordinateY * inverseWavelengthMeters;
    const double scaledZ = coordinateZ * inverseWavelengthMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const double fractionX = scaledX - floorX;
    const double fractionY = scaledY - floorY;
    const double fractionZ = scaledZ - floorZ;
    const auto fade = [](double value) noexcept -> double {
        return value * value * value * (value * (value * 6.0 - 15.0) + 10.0);
    };
    const double fadeX = fade(fractionX);
    const double fadeY = fade(fractionY);
    const double fadeZ = fade(fractionZ);

    const std::uint32_t saltLow = static_cast<std::uint32_t>(seedSalt);
    const std::uint32_t saltHigh = static_cast<std::uint32_t>(seedSalt >> 32U);
    const std::uint32_t hashX0 = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorX)) * 0x9E3779B1U + saltLow;
    const std::uint32_t hashY0 = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorY)) * 0x85EBCA77U + saltHigh;
    const std::uint32_t hashZ0 =
        static_cast<std::uint32_t>(static_cast<std::int64_t>(floorZ)) * 0xC2B2AE3DU + (saltLow ^ saltHigh);
    const std::uint32_t hashX1 = hashX0 + 0x9E3779B1U;
    const std::uint32_t hashY1 = hashY0 + 0x85EBCA77U;
    const std::uint32_t hashZ1 = hashZ0 + 0xC2B2AE3DU;

    struct CornerBlend {
        double gradientX = 0.0;
        double gradientY = 0.0;
        double gradientZ = 0.0;
        double dotValue = 0.0;
    };

    const auto mixCorner = [](const CornerBlend& start, const CornerBlend& end, double weight) noexcept -> CornerBlend {
        return {std::fma(weight, end.gradientX - start.gradientX, start.gradientX),
                std::fma(weight, end.gradientY - start.gradientY, start.gradientY),
                std::fma(weight, end.gradientZ - start.gradientZ, start.gradientZ),
                std::fma(weight, end.dotValue - start.dotValue, start.dotValue)};
    };
    const auto sampleCorner = [](std::uint32_t hashX, std::uint32_t hashY, std::uint32_t hashZ, double offsetX,
                                 double offsetY, double offsetZ) noexcept -> CornerBlend {
        const auto& entry = tectonicPerlinGradientTable[(((hashX + hashY) ^ hashZ) * 0x2C1B3C6DU) >> 28U];
        return {entry[0U], entry[1U], entry[2U],
                std::fma(entry[0U], offsetX, std::fma(entry[1U], offsetY, entry[2U] * offsetZ))};
    };
    const auto sampleSlice = [&](std::uint32_t hashZ, double offsetZ, double& differenceXOutput,
                                 double& differenceYOutput) noexcept -> CornerBlend {
        const double shiftedX = fractionX - 1.0;
        const double shiftedY = fractionY - 1.0;
        const CornerBlend corner00 = sampleCorner(hashX0, hashY0, hashZ, fractionX, fractionY, offsetZ);
        const CornerBlend corner10 = sampleCorner(hashX1, hashY0, hashZ, shiftedX, fractionY, offsetZ);
        const CornerBlend corner01 = sampleCorner(hashX0, hashY1, hashZ, fractionX, shiftedY, offsetZ);
        const CornerBlend corner11 = sampleCorner(hashX1, hashY1, hashZ, shiftedX, shiftedY, offsetZ);
        const CornerBlend mixX0 = mixCorner(corner00, corner10, fadeX);
        const CornerBlend mixX1 = mixCorner(corner01, corner11, fadeX);
        const double deltaX0 = corner10.dotValue - corner00.dotValue;
        differenceXOutput = std::fma(fadeY, (corner11.dotValue - corner01.dotValue) - deltaX0, deltaX0);
        differenceYOutput = mixX1.dotValue - mixX0.dotValue;
        return mixCorner(mixX0, mixX1, fadeY);
    };

    double differenceX0 = 0.0;
    double differenceY0 = 0.0;
    double differenceX1 = 0.0;
    double differenceY1 = 0.0;
    const CornerBlend sliceZero = sampleSlice(hashZ0, fractionZ, differenceX0, differenceY0);
    const CornerBlend sliceOne = sampleSlice(hashZ1, fractionZ - 1.0, differenceX1, differenceY1);
    const CornerBlend blended = mixCorner(sliceZero, sliceOne, fadeZ);
    const auto fadeSlope = [](double value) noexcept -> double {
        const double shifted = value - 1.0;
        return 30.0 * value * value * shifted * shifted;
    };
    return {blended.dotValue * tectonicPerlinNormalizationGain,
            glm::dvec3{std::fma(fadeSlope(fractionX), std::fma(fadeZ, differenceX1 - differenceX0, differenceX0),
                                blended.gradientX),
                       std::fma(fadeSlope(fractionY), std::fma(fadeZ, differenceY1 - differenceY0, differenceY0),
                                blended.gradientY),
                       std::fma(fadeSlope(fractionZ), sliceOne.dotValue - sliceZero.dotValue, blended.gradientZ)} *
                (inverseWavelengthMeters * tectonicPerlinNormalizationGain)};
}

[[nodiscard]] inline ScalarTangentGradient evaluateProjectedQuinticNoise(const SphericalTangentVector& point,
                                                                         double inverseWavelengthMeters,
                                                                         std::uint64_t seedSalt) noexcept {
    const NoiseValueAndGradient sample = evaluateQuinticNoiseWithGradient(point.value.x, point.value.y, point.value.z,
                                                                          inverseWavelengthMeters, seedSalt);
    return {sample.value,
            {glm::dot(sample.gradientPerMeter, point.eastDerivative),
             glm::dot(sample.gradientPerMeter, point.northDerivative)}};
}

// Symmetric coherence-gated two-tap strike filter: invariant under strikeAxis -> -strikeAxis, exact spherical
// Christoffel derivatives, and C^2 smooth reduction to isotropic noise as effectiveCoherence -> 0 at disclinations
// or poles.
[[nodiscard]] inline ScalarTangentGradient evaluateStrikeAlignedNoise(
    const SphericalTangentVector& worldPoint, double wavelengthMeters, double inverseWavelengthMeters,
    const SphericalTangentVector& strikeAxis, double effectiveCoherence, glm::dvec2 effectiveCoherenceGradient,
    std::uint64_t seedSalt) noexcept {
    if (!(effectiveCoherence > 0.0)) {
        return evaluateProjectedQuinticNoise(worldPoint, inverseWavelengthMeters, seedSalt);
    }
    const double baseOffset = tectonicStrikeFilterOffsetRatio * wavelengthMeters;
    const double offsetScale = baseOffset * effectiveCoherence;
    const glm::dvec2 offsetGradient = baseOffset * effectiveCoherenceGradient;
    const SphericalTangentVector positivePoint =
        offsetSpatialPoint(worldPoint, strikeAxis, offsetScale, offsetGradient);
    const SphericalTangentVector negativePoint =
        offsetSpatialPoint(worldPoint, strikeAxis, -offsetScale, -offsetGradient);
    const ScalarTangentGradient positive =
        evaluateProjectedQuinticNoise(positivePoint, inverseWavelengthMeters, seedSalt);
    const ScalarTangentGradient negative =
        evaluateProjectedQuinticNoise(negativePoint, inverseWavelengthMeters, seedSalt);
    const double gainDelta = tectonicInverseSquareRootTwo - 0.5;
    const double gain = 0.5 + gainDelta * effectiveCoherence;
    const double sumValue = positive.value + negative.value;
    return {gain * sumValue, gain * (positive.gradientEastNorth + negative.gradientEastNorth) +
                                 (gainDelta * sumValue) * effectiveCoherenceGradient};
}

// Exact C-infinity hybrid Lorentzian + squared angular ridge crease in (0, 1] for crisp faceted alpine crests.
[[nodiscard]] inline ScalarTangentGradient evaluateSmoothRidge(const ScalarTangentGradient& signal,
                                                               double sharpness) noexcept {
    const double scaledSquared = sharpness * signal.value * signal.value;
    const double lorentzian = 1.0 / (1.0 + scaledSquared);
    const double lorentzianSlope = -2.0 * sharpness * signal.value * lorentzian * lorentzian;
    const double creaseRoot = std::sqrt(scaledSquared + tectonicRidgeCreaseFloorSquared);
    const double inverseOnePlusRoot = 1.0 / (1.0 + creaseRoot);
    const double angularBase = (1.0 + tectonicRidgeCreaseFloor) * inverseOnePlusRoot;
    const double angular = angularBase * angularBase;
    const double angularSlope = -2.0 * angular * (sharpness * signal.value) * inverseOnePlusRoot / creaseRoot;
    constexpr double angularWeight = tectonicRidgeAngularWeight;
    constexpr double lorentzianWeight = 1.0 - angularWeight;
    return {lorentzianWeight * lorentzian + angularWeight * angular,
            (lorentzianWeight * lorentzianSlope + angularWeight * angularSlope) * signal.gradientEastNorth};
}

} // namespace detail

// Evaluates canonical resolution-independent multiscale tectonic mountain, rift, fault-scarp, and continental-shield
// relief alongside its exact analytical tangent gradient (dElevation/dEast, dElevation/dNorth) in meters per meter.
[[nodiscard]] TectonicLandformSample evaluateTectonicMountainRelief(const TectonicLandformQuery& query) noexcept;

} // namespace derivean::engine::surfaceExplorer
