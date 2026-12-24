#pragma once

#include "surface-relief/constant/TectonicLandformConstants.hpp"
#include "surface-relief/fn/InterpolateSurfaceProcessFields.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"
#include "surface-relief/schema/SurfaceProcessReliefFields.hpp"
#include "surface-relief/schema/TectonicLandformSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <span>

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
    double scarpPolarityCrossStrike = 0.0;
    double topographicGradientEast = 0.0;
    double topographicGradientNorth = 0.0;
};

namespace detail {

struct NoiseValueAndGradient {
    double value = 0.0;
    glm::dvec3 gradientPerMeter{0.0, 0.0, 0.0};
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

// Symmetric two-tap strike filter: bit-for-bit invariant under strikeAxisUnit -> -strikeAxisUnit.
[[nodiscard]] inline NoiseValueAndGradient evaluateStrikeAlignedNoise(const glm::dvec3& worldMeters,
                                                                      double wavelengthMeters,
                                                                      double inverseWavelengthMeters,
                                                                      const glm::dvec3& strikeAxisUnit,
                                                                      std::uint64_t seedSalt) noexcept {
    const glm::dvec3 offset = strikeAxisUnit * (tectonicStrikeFilterOffsetRatio * wavelengthMeters);
    const auto positive = evaluateQuinticNoiseWithGradient(worldMeters.x + offset.x, worldMeters.y + offset.y,
                                                           worldMeters.z + offset.z, inverseWavelengthMeters, seedSalt);
    const auto negative = evaluateQuinticNoiseWithGradient(worldMeters.x - offset.x, worldMeters.y - offset.y,
                                                           worldMeters.z - offset.z, inverseWavelengthMeters, seedSalt);
    return {tectonicInverseSquareRootTwo * (positive.value + negative.value),
            tectonicInverseSquareRootTwo * (positive.gradientPerMeter + negative.gradientPerMeter)};
}

// Exact C-infinity rational Lorentzian ridge r(x) = 1 / (1 + sharpness * x^2) with zero square-roots.
[[nodiscard]] inline NoiseValueAndGradient evaluateSmoothRidge(const NoiseValueAndGradient& signal,
                                                               double sharpness) noexcept {
    const double ridgeHeight = 1.0 / (1.0 + sharpness * signal.value * signal.value);
    return {ridgeHeight, signal.gradientPerMeter * (-2.0 * sharpness * signal.value * ridgeHeight * ridgeHeight)};
}

} // namespace detail

// Interpolates three Delaunay-corner tangent strike directions nematically using the double-angle orientation tensor
// (cos 2*theta, sin 2*theta) so 180-degree strike sign flips across symmetric ridge crests produce zero discontinuities
// (Bigun & Granlund 1987; docs/credits.md).
[[nodiscard]] inline glm::dvec2 interpolateNematicStrikeDirection(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth,
    const std::array<double, 3U>& barycentricWeights) noexcept {
    double cosineSum = 0.0;
    double sineSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
        const glm::dvec2 strike = cornerStrikeEastNorth[corner];
        const double lengthSquared = glm::dot(strike, strike);
        if (weight > 0.0 && std::isfinite(lengthSquared) && lengthSquared > 1.0e-24) {
            const double scale = weight / lengthSquared;
            cosineSum += scale * (strike.x * strike.x - strike.y * strike.y);
            sineSum += scale * (2.0 * strike.x * strike.y);
        }
    }
    const double tensorSquared = cosineSum * cosineSum + sineSum * sineSum;
    if (!std::isfinite(tensorSquared) || !(tensorSquared > 1.0e-24)) {
        return {1.0, 0.0};
    }
    const double angleRadians = 0.5 * std::atan2(sineSum, cosineSum);
    return {std::cos(angleRadians), std::sin(angleRadians)};
}

// Interpolates signed cross-strike scarp polarity across three Delaunay corners by blending the 180-degree-invariant
// asymmetry vector polarity * (strikeNorth, -strikeEast) and projecting onto the resolved nematic cross-strike normal.
[[nodiscard]] inline double interpolateSignInvariantScarpPolarity(
    const std::array<glm::dvec2, 3U>& cornerStrikeEastNorth, const std::array<double, 3U>& cornerScarpPolarities,
    const std::array<double, 3U>& barycentricWeights, glm::dvec2 resolvedStrikeEastNorth) noexcept {
    double asymmetryEast = 0.0;
    double asymmetryNorth = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = std::max(0.0, barycentricWeights[corner]);
        const double polarity = cornerScarpPolarities[corner];
        const glm::dvec2 strike = cornerStrikeEastNorth[corner];
        const double lengthSquared = glm::dot(strike, strike);
        if (weight > 0.0 && std::isfinite(polarity) && std::isfinite(lengthSquared) && lengthSquared > 1.0e-24) {
            const double scale = (weight * std::clamp(polarity, -1.0, 1.0)) / std::sqrt(lengthSquared);
            asymmetryEast += scale * strike.y;
            asymmetryNorth -= scale * strike.x;
        }
    }
    const double strikeSquared = glm::dot(resolvedStrikeEastNorth, resolvedStrikeEastNorth);
    if (!std::isfinite(strikeSquared) || !(strikeSquared > 1.0e-24)) {
        return 0.0;
    }
    const double projected = (asymmetryEast * resolvedStrikeEastNorth.y - asymmetryNorth * resolvedStrikeEastNorth.x) /
                             std::sqrt(strikeSquared);
    return std::isfinite(projected) ? std::clamp(projected, -1.0, 1.0) : 0.0;
}

// Populates tectonic deformation, nematically interpolated strike, sign-invariant scarp polarity, and macro gradients
// of a TectonicLandformQuery from authoritative SurfaceProcessReliefFields across a Delaunay triangle.
inline void populateTectonicQueryDeformationFields(const SurfaceProcessReliefFields& processFields,
                                                   const std::array<std::uint32_t, 3U>& vertexCellIndices,
                                                   const std::array<double, 3U>& barycentricWeights,
                                                   TectonicLandformQuery& targetQuery) noexcept {
    const auto& deformation = processFields.deformation;
    const auto blend = [&](std::span<const float> values, float fallback) noexcept -> double {
        return barycentricWeights[0U] * readSafeProcessVectorValue(values, vertexCellIndices[0U], fallback) +
               barycentricWeights[1U] * readSafeProcessVectorValue(values, vertexCellIndices[1U], fallback) +
               barycentricWeights[2U] * readSafeProcessVectorValue(values, vertexCellIndices[2U], fallback);
    };
    targetQuery.crustalThicknessMeters = std::max(0.0, blend(deformation.crustalThicknessMeters, 7'000.0f));
    targetQuery.deviatoricShearRatePerSecond = std::max(0.0, blend(deformation.deviatoricShearRatePerSecond, 0.0f));
    targetQuery.topographicGradientEast = blend(deformation.topographicGradientEast, 0.0f);
    targetQuery.topographicGradientNorth = blend(deformation.topographicGradientNorth, 0.0f);
    std::array<glm::dvec2, 3U> strikes{};
    std::array<double, 3U> polarities{};
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cell = vertexCellIndices[corner];
        strikes[corner] = {readSafeProcessVectorValue(deformation.principalStrikeEast, cell, 1.0f),
                           readSafeProcessVectorValue(deformation.principalStrikeNorth, cell, 0.0f)};
        polarities[corner] = readSafeProcessVectorValue(deformation.scarpPolarityCrossStrike, cell, 0.0f);
    }
    const glm::dvec2 resolved = interpolateNematicStrikeDirection(strikes, barycentricWeights);
    targetQuery.principalStrikeEast = resolved.x;
    targetQuery.principalStrikeNorth = resolved.y;
    targetQuery.scarpPolarityCrossStrike =
        interpolateSignInvariantScarpPolarity(strikes, polarities, barycentricWeights, resolved);
}

// Evaluates canonical resolution-independent multiscale tectonic mountain, rift, fault-scarp, and continental-shield
// relief alongside its exact analytical tangent gradient (dElevation/dEast, dElevation/dNorth) in meters per meter.
[[nodiscard]] TectonicLandformSample evaluateTectonicMountainRelief(const TectonicLandformQuery& query) noexcept;

} // namespace derivean::engine::surfaceExplorer
