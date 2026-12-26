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
    const double scaledX = coordinateX * inverseWavelengthMeters, scaledY = coordinateY * inverseWavelengthMeters,
                 scaledZ = coordinateZ * inverseWavelengthMeters;
    const double floorX = std::floor(scaledX), floorY = std::floor(scaledY), floorZ = std::floor(scaledZ);
    const double fractionX = scaledX - floorX, fractionY = scaledY - floorY, fractionZ = scaledZ - floorZ;
    const double shiftedX = fractionX - 1.0, shiftedY = fractionY - 1.0, shiftedZ = fractionZ - 1.0;
    const double fractionXSquared = fractionX * fractionX, fractionYSquared = fractionY * fractionY,
                 fractionZSquared = fractionZ * fractionZ;
    const double fadeX = fractionXSquared * fractionX * (fractionX * (fractionX * 6.0 - 15.0) + 10.0);
    const double fadeY = fractionYSquared * fractionY * (fractionY * (fractionY * 6.0 - 15.0) + 10.0);
    const double fadeZ = fractionZSquared * fractionZ * (fractionZ * (fractionZ * 6.0 - 15.0) + 10.0);

    const std::uint32_t saltLow = static_cast<std::uint32_t>(seedSalt);
    const std::uint32_t saltHigh = static_cast<std::uint32_t>(seedSalt >> 32U);
    const std::uint32_t hashX0 = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorX)) * 0x9E3779B1U + saltLow;
    const std::uint32_t hashY0 = static_cast<std::uint32_t>(static_cast<std::int64_t>(floorY)) * 0x85EBCA77U + saltHigh;
    const std::uint32_t hashZ0 =
        static_cast<std::uint32_t>(static_cast<std::int64_t>(floorZ)) * 0xC2B2AE3DU + (saltLow ^ saltHigh);
    const std::uint32_t hashX1 = hashX0 + 0x9E3779B1U;
    const std::uint32_t hashY1 = hashY0 + 0x85EBCA77U;
    const std::uint32_t hashZ1 = hashZ0 + 0xC2B2AE3DU;
    const std::uint32_t combinedHash00 = hashX0 + hashY0, combinedHash10 = hashX1 + hashY0;
    const std::uint32_t combinedHash01 = hashX0 + hashY1, combinedHash11 = hashX1 + hashY1;

    struct CornerBlend {
        double gradientX = 0.0;
        double gradientY = 0.0;
        double gradientZ = 0.0;
        double dotValue = 0.0;
    };

    const auto mixCorner = [](const CornerBlend& start, const CornerBlend& end, double weight) noexcept -> CornerBlend {
        return {start.gradientX + weight * (end.gradientX - start.gradientX),
                start.gradientY + weight * (end.gradientY - start.gradientY),
                start.gradientZ + weight * (end.gradientZ - start.gradientZ),
                start.dotValue + weight * (end.dotValue - start.dotValue)};
    };
    const auto sampleCorner = [](std::uint32_t combinedHashXY, std::uint32_t hashZ, double offsetX, double offsetY,
                                 double offsetZ) noexcept -> CornerBlend {
        const auto& entry = tectonicPerlinGradientTable[((combinedHashXY ^ hashZ) * 0x2C1B3C6DU) >> 28U];
        return {entry[0U], entry[1U], entry[2U], entry[0U] * offsetX + entry[1U] * offsetY + entry[2U] * offsetZ};
    };
    const auto sampleSlice = [&](std::uint32_t hashZ, double offsetZ, double& differenceXOutput,
                                 double& differenceYOutput) noexcept -> CornerBlend {
        const CornerBlend corner00 = sampleCorner(combinedHash00, hashZ, fractionX, fractionY, offsetZ);
        const CornerBlend corner10 = sampleCorner(combinedHash10, hashZ, shiftedX, fractionY, offsetZ);
        const CornerBlend corner01 = sampleCorner(combinedHash01, hashZ, fractionX, shiftedY, offsetZ);
        const CornerBlend corner11 = sampleCorner(combinedHash11, hashZ, shiftedX, shiftedY, offsetZ);
        const CornerBlend mixX0 = mixCorner(corner00, corner10, fadeX);
        const CornerBlend mixX1 = mixCorner(corner01, corner11, fadeX);
        const double deltaX0 = corner10.dotValue - corner00.dotValue;
        differenceXOutput = deltaX0 + fadeY * ((corner11.dotValue - corner01.dotValue) - deltaX0);
        differenceYOutput = mixX1.dotValue - mixX0.dotValue;
        return mixCorner(mixX0, mixX1, fadeY);
    };

    double differenceX0 = 0.0, differenceY0 = 0.0, differenceX1 = 0.0, differenceY1 = 0.0;
    const CornerBlend sliceZero = sampleSlice(hashZ0, fractionZ, differenceX0, differenceY0);
    const CornerBlend sliceOne = sampleSlice(hashZ1, shiftedZ, differenceX1, differenceY1);
    const CornerBlend blended = mixCorner(sliceZero, sliceOne, fadeZ);
    const double fadeSlopeX = 30.0 * fractionXSquared * shiftedX * shiftedX;
    const double fadeSlopeY = 30.0 * fractionYSquared * shiftedY * shiftedY;
    const double fadeSlopeZ = 30.0 * fractionZSquared * shiftedZ * shiftedZ;
    return {blended.dotValue * tectonicPerlinNormalizationGain,
            glm::dvec3{blended.gradientX + fadeSlopeX * (differenceX0 + fadeZ * (differenceX1 - differenceX0)),
                       blended.gradientY + fadeSlopeY * (differenceY0 + fadeZ * (differenceY1 - differenceY0)),
                       blended.gradientZ + fadeSlopeZ * (sliceOne.dotValue - sliceZero.dotValue)} *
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

// Symmetric coherence-gated four-tap strike filter: invariant under strikeAxis -> -strikeAxis, exact spherical
// Christoffel derivatives via algebraic sum/difference projection, and C^2 smooth reduction to isotropic noise as
// effectiveCoherence -> 0 at disclinations or poles.
[[nodiscard]] inline ScalarTangentGradient evaluateStrikeAlignedNoise(
    const SphericalTangentVector& worldPoint, double wavelengthMeters, double inverseWavelengthMeters,
    const SphericalTangentVector& strikeAxis, double effectiveCoherence, glm::dvec2 effectiveCoherenceGradient,
    std::uint64_t seedSalt) noexcept {
    if (!(effectiveCoherence > 0.0)) {
        return evaluateProjectedQuinticNoise(worldPoint, inverseWavelengthMeters, seedSalt);
    }
    const double innerBaseOffset = tectonicStrikeInnerOffsetRatio * wavelengthMeters;
    const double outerBaseOffset = tectonicStrikeOuterOffsetRatio * wavelengthMeters;
    const double innerOffset = innerBaseOffset * effectiveCoherence;
    const double outerOffset = outerBaseOffset * effectiveCoherence;
    const glm::dvec3 innerDelta = innerOffset * strikeAxis.value;
    const glm::dvec3 outerDelta = outerOffset * strikeAxis.value;
    const glm::dvec3 center = worldPoint.value;
    const NoiseValueAndGradient innerPositive = evaluateQuinticNoiseWithGradient(
        center.x + innerDelta.x, center.y + innerDelta.y, center.z + innerDelta.z, inverseWavelengthMeters, seedSalt);
    const NoiseValueAndGradient innerNegative = evaluateQuinticNoiseWithGradient(
        center.x - innerDelta.x, center.y - innerDelta.y, center.z - innerDelta.z, inverseWavelengthMeters, seedSalt);
    const NoiseValueAndGradient outerPositive = evaluateQuinticNoiseWithGradient(
        center.x + outerDelta.x, center.y + outerDelta.y, center.z + outerDelta.z, inverseWavelengthMeters, seedSalt);
    const NoiseValueAndGradient outerNegative = evaluateQuinticNoiseWithGradient(
        center.x - outerDelta.x, center.y - outerDelta.y, center.z - outerDelta.z, inverseWavelengthMeters, seedSalt);

    const double weightedValue = tectonicStrikeInnerTapWeight * (innerPositive.value + innerNegative.value) +
                                 tectonicStrikeOuterTapWeight * (outerPositive.value + outerNegative.value);
    const glm::dvec3 sumGradient =
        tectonicStrikeInnerTapWeight * (innerPositive.gradientPerMeter + innerNegative.gradientPerMeter) +
        tectonicStrikeOuterTapWeight * (outerPositive.gradientPerMeter + outerNegative.gradientPerMeter);
    const glm::dvec3 weightedDifferenceGradient =
        (tectonicStrikeInnerTapWeight * innerBaseOffset) *
            (innerPositive.gradientPerMeter - innerNegative.gradientPerMeter) +
        (tectonicStrikeOuterTapWeight * outerBaseOffset) *
            (outerPositive.gradientPerMeter - outerNegative.gradientPerMeter);
    const double strikeDifferenceProjection = glm::dot(weightedDifferenceGradient, strikeAxis.value);
    const glm::dvec2 weightedTangentGradient{
        glm::dot(sumGradient, worldPoint.eastDerivative) +
            effectiveCoherence * glm::dot(weightedDifferenceGradient, strikeAxis.eastDerivative) +
            strikeDifferenceProjection * effectiveCoherenceGradient.x,
        glm::dot(sumGradient, worldPoint.northDerivative) +
            effectiveCoherence * glm::dot(weightedDifferenceGradient, strikeAxis.northDerivative) +
            strikeDifferenceProjection * effectiveCoherenceGradient.y};
    const double gainDelta = tectonicStrikeFullCoherenceGain - 1.0;
    const double gain = 1.0 + gainDelta * effectiveCoherence;
    return {gain * weightedValue,
            gain * weightedTangentGradient + (gainDelta * weightedValue) * effectiveCoherenceGradient};
}

// Two-tap symmetric along-strike elongation filter for meso/sub-ridge octaves: 100% invariant under strikeAxis ->
// -strikeAxis, exact spherical Christoffel derivatives, and C^2 smooth reduction to isotropic at coherence -> 0.
[[nodiscard]] inline ScalarTangentGradient evaluateTwoTapStrikeAlignedNoise(
    const SphericalTangentVector& point, double wavelengthMeters, double inverseWavelengthMeters,
    const SphericalTangentVector& strikeAxis, double effectiveCoherence, glm::dvec2 effectiveCoherenceGradient,
    std::uint64_t seedSalt) noexcept {
    if (!(effectiveCoherence > 0.0)) {
        return evaluateProjectedQuinticNoise(point, inverseWavelengthMeters, seedSalt);
    }
    constexpr double halfOffsetRatio = 0.44;
    constexpr double coherenceGainDelta = 0.32;
    const double baseOffset = halfOffsetRatio * wavelengthMeters;
    const glm::dvec3 delta = (baseOffset * effectiveCoherence) * strikeAxis.value;
    const NoiseValueAndGradient positive = evaluateQuinticNoiseWithGradient(
        point.value.x + delta.x, point.value.y + delta.y, point.value.z + delta.z, inverseWavelengthMeters, seedSalt);
    const NoiseValueAndGradient negative = evaluateQuinticNoiseWithGradient(
        point.value.x - delta.x, point.value.y - delta.y, point.value.z - delta.z, inverseWavelengthMeters, seedSalt);
    const double averageValue = 0.5 * (positive.value + negative.value);
    const glm::dvec3 sumGradient = 0.5 * (positive.gradientPerMeter + negative.gradientPerMeter);
    const glm::dvec3 differenceGradient = (0.5 * baseOffset) * (positive.gradientPerMeter - negative.gradientPerMeter);
    const double strikeDifferenceProjection = glm::dot(differenceGradient, strikeAxis.value);
    const glm::dvec2 tangentGradient{glm::dot(sumGradient, point.eastDerivative) +
                                         effectiveCoherence * glm::dot(differenceGradient, strikeAxis.eastDerivative) +
                                         strikeDifferenceProjection * effectiveCoherenceGradient.x,
                                     glm::dot(sumGradient, point.northDerivative) +
                                         effectiveCoherence * glm::dot(differenceGradient, strikeAxis.northDerivative) +
                                         strikeDifferenceProjection * effectiveCoherenceGradient.y};
    const double gain = 1.0 + coherenceGainDelta * effectiveCoherence;
    return {gain * averageValue,
            gain * tangentGradient + (coherenceGainDelta * averageValue) * effectiveCoherenceGradient};
}

// Exact C-infinity hybrid Lorentzian + rational-exponential faceted ridge crease in (0, 1] for crisp sustained alpine
// flanks without transcendental exp() overhead.
[[nodiscard]] inline ScalarTangentGradient evaluateSmoothRidge(const ScalarTangentGradient& signal, double sharpness,
                                                               double decayRate,
                                                               double angularWeight = tectonicRidgeAngularWeight,
                                                               double creaseFloor = tectonicRidgeCreaseFloor) noexcept {
    const double signalSquared = signal.value * signal.value;
    const double scaledSquared = sharpness * signalSquared;
    const double lorentzian = 1.0 / (1.0 + scaledSquared);
    const double lorentzianSlope = -2.0 * sharpness * signal.value * lorentzian * lorentzian;
    const double creaseRoot = std::sqrt(signalSquared + creaseFloor * creaseFloor);
    const double inverseBase = 1.0 / (1.0 + 0.25 * decayRate * (creaseRoot - creaseFloor));
    const double inverseSquared = inverseBase * inverseBase;
    const double angular = inverseSquared * inverseSquared;
    const double angularSlope = -decayRate * angular * inverseBase * (signal.value / creaseRoot);
    const double lorentzianWeight = 1.0 - angularWeight;
    return {lorentzianWeight * lorentzian + angularWeight * angular,
            (lorentzianWeight * lorentzianSlope + angularWeight * angularSlope) * signal.gradientEastNorth};
}

} // namespace detail

// Evaluates canonical resolution-independent multiscale tectonic mountain, rift, fault-scarp, and continental-shield
// relief alongside its exact analytical tangent gradient (dElevation/dEast, dElevation/dNorth) in meters per meter.
[[nodiscard]] TectonicLandformSample evaluateTectonicMountainRelief(const TectonicLandformQuery& query) noexcept;

} // namespace derivean::engine::surfaceExplorer
