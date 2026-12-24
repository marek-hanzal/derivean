#pragma once

#include "surface-relief/constant/FluvialCanyonConstants.hpp"
#include "surface-relief/fn/SphericalTangentFrame.hpp"
#include "surface-relief/schema/FluvialCanyonSample.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::engine::surfaceExplorer {

// Canonical LOD-independent physical query for multiscale fluvial valleys, terraced canyons, glacial troughs,
// and nonlinear hillslope caprock benches / talus scree (strictly independent of filter width or chunk spacing).
struct FluvialCanyonQuery {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double preFluvialElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
    bool hasNearbyWaterBaseLevel = false;
    glm::dvec2 preFluvialGradientEastNorth{0.0, 0.0};
    glm::dvec2 downhillFlowEastNorth{0.0, 0.0};
    bool useGradientFlowFallback = false;
    double surfaceTemperatureKelvin = 288.0;
    double liquidMassFraction = 0.0;
    SurfaceProcessPointSample processSample{};
    bool hasSurfaceHydrosphere = false;
};

// Evaluates continuous physics-driven multiscale 3D fluvial canyons, branching valleys, parabolic glacial troughs,
// stratigraphic caprock ledges, Roering (1999) talus aprons, and exact analytical east/north tangent gradients.
[[nodiscard]] FluvialCanyonSample evaluateFluvialCanyonAndTalusRelief(const FluvialCanyonQuery& query) noexcept;

namespace detail::fluvial {

using WarpedSpatialPoint = SphericalTangentVector;
using SphericalTangentFrame = detail::SphericalTangentFrame;

struct ScalarSlopePair {
    double value = 0.0;
    double slope = 0.0;
};

// Register-resident 3-double homogeneous floating-point aggregate dual scalar with exact east/north tangent gradient.
struct DualScalar {
    double value = 0.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};

    [[nodiscard]] friend DualScalar operator+(DualScalar first, DualScalar second) noexcept {
        return {first.value + second.value, first.gradientEastNorth + second.gradientEastNorth};
    }

    [[nodiscard]] friend DualScalar operator+(DualScalar operand, double scalar) noexcept {
        return {operand.value + scalar, operand.gradientEastNorth};
    }

    [[nodiscard]] friend DualScalar operator-(DualScalar first, DualScalar second) noexcept {
        return {first.value - second.value, first.gradientEastNorth - second.gradientEastNorth};
    }

    [[nodiscard]] friend DualScalar operator-(double scalar, DualScalar operand) noexcept {
        return {scalar - operand.value, -operand.gradientEastNorth};
    }

    [[nodiscard]] friend DualScalar operator*(DualScalar first, DualScalar second) noexcept {
        return {first.value * second.value,
                first.gradientEastNorth * second.value + second.gradientEastNorth * first.value};
    }

    [[nodiscard]] friend DualScalar operator*(double scalar, DualScalar operand) noexcept {
        return {scalar * operand.value, scalar * operand.gradientEastNorth};
    }
};

struct QuinticLatticeBasis {
    std::array<std::uint32_t, 8U> cornerHashes{};
    glm::dvec3 fraction{0.0, 0.0, 0.0};
    glm::dvec3 fade{0.0, 0.0, 0.0};
    glm::dvec3 fadeDerivative{0.0, 0.0, 0.0};
    double inverseWavelength = 1.0;
};

[[nodiscard]] inline double smoothStep(double lower, double upper, double value) noexcept {
    const double clamped = std::clamp((value - lower) / (upper - lower), 0.0, 1.0);
    return clamped * clamped * (3.0 - 2.0 * clamped);
}

[[nodiscard]] inline ScalarSlopePair smoothRampWithSlope(double lower, double upper, double input) noexcept {
    const double inverseSpan = 1.0 / (upper - lower);
    const double clamped = std::clamp((input - lower) * inverseSpan, 0.0, 1.0);
    return {clamped * clamped * (3.0 - 2.0 * clamped), (6.0 * clamped * (1.0 - clamped)) * inverseSpan};
}

[[nodiscard]] inline DualScalar smoothStep(double lower, double upper, DualScalar input) noexcept {
    const ScalarSlopePair ramp = smoothRampWithSlope(lower, upper, input.value);
    return {ramp.value, ramp.slope * input.gradientEastNorth};
}

[[nodiscard]] inline ScalarSlopePair multiplyPairs(ScalarSlopePair first, ScalarSlopePair second) noexcept {
    return {first.value * second.value, first.slope * second.value + first.value * second.slope};
}

[[nodiscard]] inline ScalarSlopePair smoothCapPowerFourScalar(ScalarSlopePair rawDepth, double limit) noexcept {
    if (!(rawDepth.value > 0.0) || !(limit > 0.0)) {
        return {};
    }
    const double ratio = rawDepth.value / limit, denominator = 1.0 + (ratio * ratio) * (ratio * ratio);
    const double inverseScale = 1.0 / std::sqrt(std::sqrt(denominator));
    return {rawDepth.value * inverseScale, (inverseScale / denominator) * rawDepth.slope};
}

[[nodiscard]] inline DualScalar smoothCapPowerFour(DualScalar rawDepth, DualScalar limit) noexcept {
    if (!(rawDepth.value > 0.0) || !(limit.value > 0.0)) {
        return {};
    }
    const double ratio = rawDepth.value / limit.value, ratioFourth = (ratio * ratio) * (ratio * ratio);
    const double denominator = 1.0 + ratioFourth, inverseScale = 1.0 / std::sqrt(std::sqrt(denominator));
    const double factor = inverseScale / denominator;
    return {rawDepth.value * inverseScale,
            factor * rawDepth.gradientEastNorth + (ratio * ratioFourth * factor) * limit.gradientEastNorth};
}

[[nodiscard]] inline DualScalar evaluateCrease(DualScalar potential, double floorValue,
                                               double inverseHalfWidth) noexcept {
    const double root = std::sqrt(potential.value * potential.value + floorValue * floorValue);
    return {(root - floorValue) * inverseHalfWidth,
            ((potential.value / root) * inverseHalfWidth) * potential.gradientEastNorth};
}

[[nodiscard]] inline WarpedSpatialPoint offsetByTangent(const WarpedSpatialPoint& base,
                                                        const WarpedSpatialPoint& tangent, double weight,
                                                        glm::dvec2 weightGradient) noexcept {
    return offsetSpatialPoint(base, tangent, weight, weightGradient);
}

[[nodiscard]] inline SphericalTangentFrame buildSphericalTangentFrame(glm::dvec3 unitDirection,
                                                                      double planetRadiusMeters) noexcept {
    return buildSharedSphericalTangentFrame(unitDirection, planetRadiusMeters);
}

[[nodiscard]] inline QuinticLatticeBasis buildQuinticLatticeBasis(glm::dvec3 positionMeters, double inverseWavelength,
                                                                  std::uint64_t seed) noexcept {
    const glm::dvec3 scaled = positionMeters * inverseWavelength, floored = glm::floor(scaled);
    const glm::dvec3 fraction = scaled - floored;
    const auto seedWord = static_cast<std::uint32_t>(seed ^ (seed >> 32U));
    const auto cellX = static_cast<std::uint32_t>(static_cast<std::int64_t>(floored.x)),
               cellY = static_cast<std::uint32_t>(static_cast<std::int64_t>(floored.y)),
               cellZ = static_cast<std::uint32_t>(static_cast<std::int64_t>(floored.z));
    const std::uint32_t hashX0 = cellX * 0x9E3779B1U, hashX1 = (cellX + 1U) * 0x9E3779B1U;
    const std::uint32_t hashY0 = (cellY * 0x85EBCA77U) ^ seedWord, hashY1 = ((cellY + 1U) * 0x85EBCA77U) ^ seedWord;
    const std::uint32_t hashZ0 = cellZ * 0xC2B2AE3DU, hashZ1 = (cellZ + 1U) * 0xC2B2AE3DU;
    std::array<std::uint32_t, 8U> hashes{hashX0 ^ hashY0 ^ hashZ0, hashX1 ^ hashY0 ^ hashZ0, hashX0 ^ hashY1 ^ hashZ0,
                                         hashX1 ^ hashY1 ^ hashZ0, hashX0 ^ hashY0 ^ hashZ1, hashX1 ^ hashY0 ^ hashZ1,
                                         hashX0 ^ hashY1 ^ hashZ1, hashX1 ^ hashY1 ^ hashZ1};
    for (std::uint32_t& mixed : hashes) {
        mixed ^= mixed >> 15U;
        mixed *= 0x2C1B3C6DU;
        mixed ^= mixed >> 12U;
    }
    return {hashes, fraction, fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0),
            30.0 * fraction * fraction * (fraction - 1.0) * (fraction - 1.0), inverseWavelength};
}

// Rebase-invariant C^2 3D quintic gradient noise with exact double-precision analytical 3D gradient (Perlin 2002).
[[nodiscard]] inline DualScalar evaluateQuinticChannel(const QuinticLatticeBasis& basis, std::uint32_t hashShift,
                                                       const WarpedSpatialPoint& point) noexcept {
    double valuesX[4U]{}, deltasX[4U]{};
    glm::dvec4 gradientsX[4U]{};
    const double fractionX = basis.fraction.x, fractionXMinusOne = fractionX - 1.0, fadeX = basis.fade.x;
    const auto& table = fluvialCanyon::isotropicUnitGradientTable;
    for (std::uint32_t edge = 0U; edge < 4U; ++edge) {
        const glm::dvec4 gradientZero = table[(basis.cornerHashes[edge * 2U] >> hashShift) & 15U];
        const glm::dvec4 gradientOne = table[(basis.cornerHashes[edge * 2U + 1U] >> hashShift) & 15U];
        const double offsetY = basis.fraction.y - static_cast<double>(edge & 1U);
        const double offsetZ = basis.fraction.z - static_cast<double>((edge >> 1U) & 1U);
        const double dotZero = gradientZero.x * fractionX + gradientZero.y * offsetY + gradientZero.z * offsetZ;
        const double dotOne = gradientOne.x * fractionXMinusOne + gradientOne.y * offsetY + gradientOne.z * offsetZ;
        deltasX[edge] = dotOne - dotZero;
        valuesX[edge] = dotZero + fadeX * deltasX[edge];
        gradientsX[edge] = gradientZero + fadeX * (gradientOne - gradientZero);
    }
    const double fadeY = basis.fade.y, fadeZ = basis.fade.z;
    const double deltaY0 = valuesX[1U] - valuesX[0U], deltaY1 = valuesX[3U] - valuesX[2U];
    const double valueY0 = valuesX[0U] + fadeY * deltaY0, valueY1 = valuesX[2U] + fadeY * deltaY1;
    const double slopeX0 = deltasX[0U] + fadeY * (deltasX[1U] - deltasX[0U]);
    const double slopeX1 = deltasX[2U] + fadeY * (deltasX[3U] - deltasX[2U]);
    const glm::dvec4 gradientY0 = gradientsX[0U] + fadeY * (gradientsX[1U] - gradientsX[0U]);
    const glm::dvec4 gradientY1 = gradientsX[2U] + fadeY * (gradientsX[3U] - gradientsX[2U]);
    const glm::dvec4 blended = gradientY0 + fadeZ * (gradientY1 - gradientY0);
    const glm::dvec3 gradientPerMeter{
        (blended.x + (slopeX0 + fadeZ * (slopeX1 - slopeX0)) * basis.fadeDerivative.x) * basis.inverseWavelength,
        (blended.y + (deltaY0 + fadeZ * (deltaY1 - deltaY0)) * basis.fadeDerivative.y) * basis.inverseWavelength,
        (blended.z + (valueY1 - valueY0) * basis.fadeDerivative.z) * basis.inverseWavelength};
    return {valueY0 + fadeZ * (valueY1 - valueY0),
            {glm::dot(gradientPerMeter, point.eastDerivative), glm::dot(gradientPerMeter, point.northDerivative)}};
}

[[nodiscard]] inline DualScalar sampleQuinticNoise(const WarpedSpatialPoint& point, double inverseWavelength,
                                                   std::uint64_t seed) noexcept {
    return evaluateQuinticChannel(buildQuinticLatticeBasis(point.value, inverseWavelength, seed), 0U, point);
}

// Branchless 1D cross-section profile p(u) in [0, 1] blending arid terraced canyons, humid floodplains, and U-troughs.
[[nodiscard]] inline DualScalar evaluateValleyProfile(DualScalar distance, DualScalar aridRatio, double humidRatio,
                                                      double glacialRatio) noexcept {
    if (distance.value >= (glacialRatio > 0.0 ? fluvialCanyon::glacialWidthExpansionFactor : 0.98)) {
        return {1.0, {0.0, 0.0}};
    }
    const auto apron = smoothRampWithSlope(0.04, 0.48, distance.value);
    const auto cliff = smoothRampWithSlope(0.38, 0.86, distance.value);
    const auto bank = smoothRampWithSlope(0.20, 0.98, distance.value);
    const auto neutral = smoothRampWithSlope(0.05, 0.92, distance.value);
    const double aridValue = 0.42 * apron.value * (0.40 + 0.60 * apron.value) + 0.58 * cliff.value;
    const double aridSlope = 0.42 * (0.40 + 1.20 * apron.value) * apron.slope + 0.58 * cliff.slope;
    const double mildValue = humidRatio * bank.value * (0.45 + 0.55 * bank.value) + (1.0 - humidRatio) * neutral.value;
    const double mildSlope = humidRatio * (0.45 + 1.10 * bank.value) * bank.slope + (1.0 - humidRatio) * neutral.slope;
    const double fluvialValue = aridRatio.value * aridValue + (1.0 - aridRatio.value) * mildValue;
    const glm::dvec2 fluvialGradient =
        (aridRatio.value * aridSlope + (1.0 - aridRatio.value) * mildSlope) * distance.gradientEastNorth +
        (aridValue - mildValue) * aridRatio.gradientEastNorth;
    if (!(glacialRatio > 0.0)) {
        return {fluvialValue, fluvialGradient};
    }
    const double scaled = distance.value * fluvialCanyon::inverseGlacialWidthExpansion, squared = scaled * scaled;
    const double glacialValue = 0.25 * squared * (2.0 - squared) + 0.75 * squared * squared * (3.0 - 2.0 * squared);
    const double glacialSlope =
        (1.0 + 9.0 * squared) * (1.0 - squared) * scaled * fluvialCanyon::inverseGlacialWidthExpansion;
    return {(1.0 - glacialRatio) * fluvialValue + glacialRatio * glacialValue,
            (1.0 - glacialRatio) * fluvialGradient + (glacialRatio * glacialSlope) * distance.gradientEastNorth};
}

} // namespace detail::fluvial
} // namespace derivean::engine::surfaceExplorer
