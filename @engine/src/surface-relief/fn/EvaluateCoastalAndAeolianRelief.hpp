#pragma once

#include "surface-relief/constant/CoastalAndAeolianLandformConstants.hpp"
#include "surface-relief/schema/CoastalAndAeolianLandformSample.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::surfaceExplorer {

// Canonical LOD-independent physical inputs for coastal (Dean 1991; Sunamura 1992) & aeolian (Claudin & Andreotti 2006)
// relief.
struct CoastalAndAeolianReliefQuery {
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double preCoastalElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
    double preCoastalGradientEast = 0.0;
    double preCoastalGradientNorth = 0.0;
    double significantWaveHeightMeters = 0.0;
    double wetDomainWeight = 1.0;
    double surfaceTemperatureKelvin = 288.0;
    double liquidMassFraction = 0.0;
    double snowIceCover = 0.0;
    double windEastMetersPerSecond = 0.0;
    double windNorthMetersPerSecond = 0.0;
    double aerodynamicDragLengthMeters = 0.5;
    bool hasNearbyWater = false;
    bool hasAtmosphere = false;
    SurfaceProcessPointSample process{};
};

namespace detail::coastalAeolian {

struct TangentJet {
    double value = 0.0;
    glm::dvec2 gradient{0.0, 0.0};

    [[nodiscard]] TangentJet operator+(TangentJet other) const noexcept {
        return {value + other.value, gradient + other.gradient};
    }

    [[nodiscard]] TangentJet operator*(double scalar) const noexcept {
        return {value * scalar, gradient * scalar};
    }

    [[nodiscard]] TangentJet operator*(TangentJet other) const noexcept {
        return {value * other.value, gradient * other.value + value * other.gradient};
    }

    [[nodiscard]] TangentJet operator/(TangentJet other) const noexcept {
        const double inverse = 1.0 / other.value, quotient = value * inverse;
        return {quotient, (gradient - quotient * other.gradient) * inverse};
    }
};

struct TrilinearBlendSample {
    double value = 0.0;
    glm::dvec3 gradient{0.0}, upperFaceSums{0.0};
};

struct QuinticLatticeCell {
    glm::dvec3 baseOriginMeters{0.0}, localFraction{0.0}, fade{0.0}, fadeSlope{0.0};
    std::array<glm::u64vec3, 2U> hashAxes{};
};

// Local spherical (east, north) tangent basis matching core::computeLocalEastNorthTangents with exact surface
// derivatives.
struct SphericalTangentFrame {
    glm::dvec3 unitNormal{0.0, 1.0, 0.0}, eastUnit{1.0, 0.0, 0.0}, northUnit{0.0, 0.0, -1.0};
    glm::dvec3 eastDerivativeAlongEast{0.0}, eastDerivativeAlongNorth{0.0};
    glm::dvec3 northDerivativeAlongEast{0.0}, northDerivativeAlongNorth{0.0};
};

[[nodiscard]] inline double clampUnit(double value) noexcept {
    return std::clamp(value, 0.0, 1.0);
}

[[nodiscard]] inline float clampUnitFloat(double value) noexcept {
    return static_cast<float>(clampUnit(value));
}

[[nodiscard]] inline glm::dvec2 multiplyPhasors(glm::dvec2 first, glm::dvec2 second) noexcept {
    return {first.x * second.x - first.y * second.y, first.x * second.y + first.y * second.x};
}

[[nodiscard]] inline glm::dvec2 dotAxisPair(glm::dvec3 value, glm::dvec3 east, glm::dvec3 north) noexcept {
    return {glm::dot(value, east), glm::dot(value, north)};
}

[[nodiscard]] inline glm::dvec2 quinticStepValueAndSlope(SmoothRampBounds bounds, double inputValue) noexcept {
    const double span = bounds.upperEdge - bounds.lowerEdge;
    if (!(span > 0.0) || inputValue <= bounds.lowerEdge || inputValue >= bounds.upperEdge) {
        return {inputValue >= bounds.upperEdge ? 1.0 : 0.0, 0.0};
    }
    const double fraction = (inputValue - bounds.lowerEdge) / span, oneMinus = 1.0 - fraction,
                 squared = fraction * fraction;
    return {squared * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0),
            (30.0 * squared * oneMinus * oneMinus) / span};
}

[[nodiscard]] inline double quinticStep(SmoothRampBounds bounds, double inputValue) noexcept {
    return quinticStepValueAndSlope(bounds, inputValue).x;
}

[[nodiscard]] inline TangentJet quinticRamp(SmoothRampBounds bounds, TangentJet inputJet) noexcept {
    const glm::dvec2 ramp = quinticStepValueAndSlope(bounds, inputJet.value);
    return {ramp.x, ramp.y * inputJet.gradient};
}

[[nodiscard]] inline TangentJet quinticBand(SmoothBandBounds bounds, TangentJet inputJet) noexcept {
    const glm::dvec2 rise = quinticStepValueAndSlope({bounds.lowerStart, bounds.lowerEnd}, inputJet.value);
    const glm::dvec2 fall = quinticStepValueAndSlope({bounds.upperStart, bounds.upperEnd}, inputJet.value);
    return {rise.x * (1.0 - fall.x), (rise.y * (1.0 - fall.x) - rise.x * fall.y) * inputJet.gradient};
}

[[nodiscard]] inline QuinticLatticeCell buildQuinticLatticeCell(const glm::dvec3& worldPositionMeters,
                                                                double cellSizeMeters) noexcept {
    const double clampedSize = std::max(cellSizeMeters, 1.0), inverseSize = 1.0 / clampedSize;
    const glm::dvec3 scaled = worldPositionMeters * inverseSize;
    const glm::dvec3 floored{std::floor(scaled.x), std::floor(scaled.y), std::floor(scaled.z)};
    const glm::dvec3 fraction = scaled - floored, oneMinus = glm::dvec3{1.0} - fraction, squared = fraction * fraction;
    const glm::dvec3 fade = squared * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0),
                     slope = (30.0 * squared * oneMinus * oneMinus) * inverseSize;
    const glm::u64vec3 base{glm::i64vec3{floored}};
    constexpr glm::u64vec3 primes{0x9E3779B97F4A7C15ULL, 0xBF58476D1CE4E5B9ULL, 0x94D049BB133111EBULL};
    return {floored * clampedSize, fraction, fade, slope, {base * primes, (base + glm::u64vec3{1ULL}) * primes}};
}

// Fast 3D SplitMix64 lattice corner hashes (Steele, Lea & Flood 2014, OOPSLA '14, section 4; docs/credits.md).
[[nodiscard]] inline std::array<std::uint32_t, 8U> hashLatticeCubeCorners(const QuinticLatticeCell& cell,
                                                                          std::uint64_t seedSalt) noexcept {
    const auto mixCorner = [&](std::size_t bitX, std::size_t bitY, std::size_t bitZ) noexcept -> std::uint32_t {
        std::uint64_t mixed = cell.hashAxes[bitX].x ^ cell.hashAxes[bitY].y ^ cell.hashAxes[bitZ].z ^ seedSalt;
        mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
        mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
        return static_cast<std::uint32_t>(mixed ^ (mixed >> 31U));
    };
    return {mixCorner(0U, 0U, 0U), mixCorner(1U, 0U, 0U), mixCorner(0U, 1U, 0U), mixCorner(1U, 1U, 0U),
            mixCorner(0U, 0U, 1U), mixCorner(1U, 0U, 1U), mixCorner(0U, 1U, 1U), mixCorner(1U, 1U, 1U)};
}

[[nodiscard]] inline TrilinearBlendSample blendTrilinearScalar(const std::array<double, 8U>& corners,
                                                               const QuinticLatticeCell& cell) noexcept {
    const double fadeX = cell.fade.x, fadeY = cell.fade.y, fadeZ = cell.fade.z;
    const double deltaX00 = corners[1U] - corners[0U], deltaX10 = corners[3U] - corners[2U],
                 deltaX01 = corners[5U] - corners[4U], deltaX11 = corners[7U] - corners[6U];
    const double x00 = corners[0U] + fadeX * deltaX00, x10 = corners[2U] + fadeX * deltaX10,
                 x01 = corners[4U] + fadeX * deltaX01, x11 = corners[6U] + fadeX * deltaX11;
    const double deltaY0 = x10 - x00, deltaY1 = x11 - x01, xy0 = x00 + fadeY * deltaY0, xy1 = x01 + fadeY * deltaY1;
    const double slopeX0 = deltaX00 + fadeY * (deltaX10 - deltaX00), slopeX1 = deltaX01 + fadeY * (deltaX11 - deltaX01),
                 face0 = corners[1U] + fadeY * (corners[3U] - corners[1U]),
                 face1 = corners[5U] + fadeY * (corners[7U] - corners[5U]);
    return {xy0 + fadeZ * (xy1 - xy0),
            {(slopeX0 + fadeZ * (slopeX1 - slopeX0)) * cell.fadeSlope.x,
             (deltaY0 + fadeZ * (deltaY1 - deltaY0)) * cell.fadeSlope.y, (xy1 - xy0) * cell.fadeSlope.z},
            {fadeX * (face0 + fadeZ * (face1 - face0)), fadeY * (x10 + fadeZ * (x11 - x10)), fadeZ * xy1}};
}

[[nodiscard]] inline glm::dvec2 smallAngleUnitPhasor(double angleRadians) noexcept {
    const double squared = angleRadians * angleRadians, fourth = squared * squared;
    return {1.0 - 0.5 * squared + fourth * (1.0 / 24.0 - squared / 720.0 + fourth / 40320.0),
            angleRadians * (1.0 - squared / 6.0 + fourth * (1.0 / 120.0 - squared / 5040.0 + fourth / 362880.0))};
}

[[nodiscard]] inline glm::dvec2 fastUnitPhasor(double angleRadians) noexcept {
    const auto quadrant = static_cast<std::int64_t>(std::floor(angleRadians * (2.0 / std::numbers::pi) + 0.5));
    const glm::dvec2 unit =
        smallAngleUnitPhasor(angleRadians - static_cast<double>(quadrant) * (0.5 * std::numbers::pi));
    const std::uint32_t quarter = static_cast<std::uint32_t>(quadrant) & 3U;
    const double sign = (quarter & 2U) != 0U ? -1.0 : 1.0;
    return (quarter & 1U) != 0U ? glm::dvec2{-sign * unit.y, sign * unit.x} : glm::dvec2{sign * unit.x, sign * unit.y};
}

// Rebase-invariant Perlin (2002) 12-edge C2 quintic gradient noise with exact analytical 3D spatial gradient.
[[nodiscard]] inline TrilinearBlendSample evaluateQuinticNoiseFromHashes(const QuinticLatticeCell& cell,
                                                                         const std::array<std::uint32_t, 8U>& hashes,
                                                                         unsigned int hashShift,
                                                                         double inverseWavelength) noexcept {
    constexpr double inverseRootTwo = 0.7071067811865475;
    std::array<glm::dvec3, 8U> gradients{};
    std::array<double, 8U> dots{};
    for (std::size_t index = 0U; index < 8U; ++index) {
        const auto& edge = perlinEdgeGradientTable[(hashes[index] >> hashShift) & 15U];
        gradients[index] = {edge[0U], edge[1U], edge[2U]};
        dots[index] =
            glm::dot(gradients[index], cell.localFraction - glm::dvec3{static_cast<double>(index & 1U),
                                                                       static_cast<double>((index >> 1U) & 1U),
                                                                       static_cast<double>((index >> 2U) & 1U)});
    }
    const auto blended = blendTrilinearScalar(dots, cell);
    const auto mixLayer = [&](std::size_t start) noexcept {
        const glm::dvec3 lower = gradients[start] + cell.fade.x * (gradients[start + 1U] - gradients[start]);
        const glm::dvec3 upper = gradients[start + 2U] + cell.fade.x * (gradients[start + 3U] - gradients[start + 2U]);
        return lower + cell.fade.y * (upper - lower);
    };
    const glm::dvec3 front = mixLayer(0U), back = mixLayer(4U);
    return {blended.value * inverseRootTwo,
            (blended.gradient + (front + cell.fade.z * (back - front)) * inverseWavelength) * inverseRootTwo,
            {}};
}

[[nodiscard]] inline TangentJet sampleProjectedNoise(const glm::dvec3& positionMeters, double wavelengthMeters,
                                                     std::uint64_t seedSalt, const glm::dvec3& axisEast,
                                                     const glm::dvec3& axisNorth) noexcept {
    const double wavelength = std::max(wavelengthMeters, 1.0);
    const auto cell = buildQuinticLatticeCell(positionMeters, wavelength);
    const auto noise =
        evaluateQuinticNoiseFromHashes(cell, hashLatticeCubeCorners(cell, seedSalt), 0U, 1.0 / wavelength);
    return {noise.value, dotAxisPair(noise.gradient, axisEast, axisNorth)};
}

[[nodiscard]] inline SphericalTangentFrame buildSphericalTangentFrame(const glm::dvec3& surfaceDirectionUnit,
                                                                      double planetRadiusMeters) noexcept {
    const double length = glm::length(surfaceDirectionUnit),
                 inverseRadius = 1.0 / std::max(planetRadiusMeters, 10'000.0);
    const glm::dvec3 unitNormal =
        (std::isfinite(length) && length > 1.0e-12) ? (surfaceDirectionUnit / length) : glm::dvec3{0.0, 1.0, 0.0};
    const bool nearPole = (unitNormal.x * unitNormal.x + unitNormal.z * unitNormal.z) < 1.0e-12;
    const glm::dvec3 poleAxis = nearPole ? glm::dvec3{0.0, 0.0, 1.0} : glm::dvec3{0.0, 1.0, 0.0};
    const glm::dvec3 eastRaw = glm::cross(poleAxis, unitNormal);
    const double eastLength = std::sqrt(std::max(glm::dot(eastRaw, eastRaw), 1.0e-24));
    const glm::dvec3 eastUnit = eastRaw / eastLength, northUnit = glm::cross(unitNormal, eastUnit);
    const auto eastDerivative = [&](const glm::dvec3& direction) noexcept {
        const glm::dvec3 raw = glm::cross(poleAxis, direction) * inverseRadius;
        return (raw - eastUnit * glm::dot(eastUnit, raw)) / eastLength;
    };
    const glm::dvec3 eastAlongEast = eastDerivative(eastUnit), eastAlongNorth = eastDerivative(northUnit),
                     northAlongEast = glm::cross(unitNormal, eastAlongEast);
    const glm::dvec3 northAlongNorth =
        glm::cross(northUnit, eastUnit) * inverseRadius + glm::cross(unitNormal, eastAlongNorth);
    return {unitNormal, eastUnit, northUnit, eastAlongEast, eastAlongNorth, northAlongEast, northAlongNorth};
}

} // namespace detail::coastalAeolian

// Evaluates canonical LOD-independent coastal (Dean 1991; Sunamura 1992) and aeolian (Bagnold 1941; Andreotti, Claudin
// & Douady 2002; Claudin & Andreotti 2006) relief together with exact analytical tangent gradients.
[[nodiscard]] CoastalAndAeolianLandformSample evaluateCoastalAndAeolianRelief(
    const CoastalAndAeolianReliefQuery& query) noexcept;

} // namespace derivean::engine::surfaceExplorer
