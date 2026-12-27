#pragma once

#include "surface-relief/constant/GlacialAndVolcanicLandformConstants.hpp"
#include "surface-relief/fn/InternalAnalyticalQuinticNoise.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Resolution-independent query for constructive mafic shields/calderas & felsic arc stratovolcanoes with lithospheric
// flexural moats.
struct GlacialAndVolcanicReliefQuery {
    glm::dvec3 unitDirection{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double preElevationMeters = 0.0;
    double macroBaseElevationMeters = 0.0;
    double waterSurfaceElevationMeters = 0.0;
    double wetWeightSum = 0.0;
    double wetDomainWeight = 0.0;
    double environmentalLapseRateKelvinPerMeter = 0.0;
    double surfaceTemperatureKelvin = 288.0;
    double liquidMassFraction = 0.0;
    glm::dvec2 preGradientEastNorth{0.0, 0.0};
    SurfaceProcessPointSample processSample{};
};

struct GlacialAndVolcanicReliefSample {
    double elevationDeltaMeters = 0.0;
    glm::dvec2 analyticalGradientEastNorth{0.0, 0.0};
    float exposedBedrockBoost = 0.0f;
    float volcanicConeWeight = 0.0f;
    float volcanicCalderaWeight = 0.0f;
    bool applied = false;
};

[[nodiscard]] inline bool isConstructiveVolcanicReliefPotentiallyActive(
    const SurfaceProcessPointSample& process) noexcept {
    return process.maficVolcanicEdificeThicknessMeters >
               static_cast<float>(glacialVolcanic::maficShieldThicknessLowerMeters) ||
           process.felsicVolcanicEdificeThicknessMeters >
               static_cast<float>(glacialVolcanic::felsicConeThicknessLowerMeters);
}

// Constructive sparse strike-deformed mafic shields, calderas, stratovolcanoes, sector collapses, and flexural moats.
[[nodiscard]] GlacialAndVolcanicReliefSample evaluateConstructiveVolcanicRelief(
    const GlacialAndVolcanicReliefQuery& query) noexcept;

namespace detail::glacialVolcanic {

using analyticalRelief::DualScalar;
using analyticalRelief::WarpedSpatialPoint;

[[nodiscard]] inline std::uint64_t hashLatticeCellThreeDimensional(std::int64_t cellX, std::int64_t cellY,
                                                                   std::int64_t cellZ, std::uint64_t seed) noexcept {
    std::uint64_t value = (static_cast<std::uint64_t>(cellX) * 0x9E3779B97F4A7C15ULL) ^
                          (static_cast<std::uint64_t>(cellY) * 0xBF58476D1CE4E5B9ULL) ^
                          (static_cast<std::uint64_t>(cellZ) * 0x94D049BB133111EBULL) ^ seed;
    value = (value ^ (value >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    value = (value ^ (value >> 27U)) * 0x94D049BB133111EBULL;
    return value ^ (value >> 31U);
}

[[nodiscard]] inline double extractHashUnitFloat(std::uint64_t hashBits, unsigned int shiftBits) noexcept {
    constexpr double inverseSixteenBit = 1.0 / 65536.0;
    return static_cast<double>((hashBits >> shiftBits) & 0xFFFFU) * inverseSixteenBit;
}

// Globally C^2 quintic envelope in [0, 1]: exact 1 at 0, exact 0 with zero first and second derivatives at 1.
[[nodiscard]] inline DualScalar evaluateCompactQuinticDecay(DualScalar normalizedDistance) noexcept {
    if (normalizedDistance.value <= 0.0) {
        return {1.0, {0.0, 0.0}};
    }
    if (normalizedDistance.value >= 1.0) {
        return {0.0, {0.0, 0.0}};
    }
    const double fraction = normalizedDistance.value;
    const double oneMinus = fraction - 1.0;
    const double squared = fraction * fraction;
    const double quintic = squared * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const double derivative = 30.0 * squared * oneMinus * oneMinus;
    return {1.0 - quintic, (-derivative) * normalizedDistance.gradientEastNorth};
}

// Regularized chord distance r = sqrt(|p - center|^2 + reg^2) and pole-free radial direction unit vector with exact
// (east, north) derivatives for radial ribs and barranco gullies.
[[nodiscard]] inline WarpedSpatialPoint buildRadialUnitDirection(const WarpedSpatialPoint& worldPoint,
                                                                 const glm::dvec3& centerMeters,
                                                                 double regularizationMeters,
                                                                 DualScalar& regularizedDistanceOut) noexcept {
    const glm::dvec3 offset = worldPoint.value - centerMeters;
    const double distance = std::sqrt(glm::dot(offset, offset) + regularizationMeters * regularizationMeters);
    const double inverseDistance = 1.0 / distance;
    const double eastSlope = glm::dot(offset, worldPoint.eastDerivative) * inverseDistance;
    const double northSlope = glm::dot(offset, worldPoint.northDerivative) * inverseDistance;
    regularizedDistanceOut = {distance, {eastSlope, northSlope}};
    const glm::dvec3 unit = offset * inverseDistance;
    return {
        unit,
        (worldPoint.eastDerivative - unit * eastSlope) * inverseDistance,
        (worldPoint.northDerivative - unit * northSlope) * inverseDistance,
    };
}

} // namespace detail::glacialVolcanic
} // namespace derivean::engine::surfaceExplorer
