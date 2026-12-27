#pragma once

#include "surface-relief/constant/GlacialAndVolcanicLandformConstants.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Resolution-independent query for alpine glacial cirques/arêtes/horns/drowned fjords/moraines and constructive
// mafic shields/calderas & felsic arc stratovolcanoes.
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
    float glacialCirqueWallWeight = 0.0f;
    float glacialMoraineWeight = 0.0f;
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

[[nodiscard]] inline bool isGlacialLandformReliefPotentiallyActive(const SurfaceProcessPointSample& process) noexcept {
    return process.equilibriumGlacierFraction > 0.01f ||
           process.glacialErosionDepthMeters > static_cast<float>(glacialVolcanic::glacialErosionActivationLowerMeters);
}

[[nodiscard]] inline bool isGlacialOrVolcanicReliefPotentiallyActive(
    const SurfaceProcessPointSample& process) noexcept {
    return isGlacialLandformReliefPotentiallyActive(process) || isConstructiveVolcanicReliefPotentiallyActive(process);
}

// Stage 1b: Constructive sparse tectonic-deformed volcanic shields, calderas, stratovolcanoes, and sector collapses.
[[nodiscard]] GlacialAndVolcanicReliefSample evaluateConstructiveVolcanicRelief(
    const GlacialAndVolcanicReliefQuery& query) noexcept;

// Stage 2b: Destructive alpine glacial cirques, arêtes, pyramidal horns, drowned coastal fjords, and moraines.
[[nodiscard]] GlacialAndVolcanicReliefSample evaluateGlacialLandformRelief(
    const GlacialAndVolcanicReliefQuery& query) noexcept;

// Combined legacy entry point running Stage 1b constructive volcanism followed causally by Stage 2b glacial relief.
[[nodiscard]] GlacialAndVolcanicReliefSample evaluateGlacialAndVolcanicRelief(
    const GlacialAndVolcanicReliefQuery& query) noexcept;

namespace detail::glacialVolcanic {

using fluvial::DualScalar;
using fluvial::WarpedSpatialPoint;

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

// Visits every shell-projected 3D lattice center in the 3x3x3 neighborhood around worldPoint on the planet sphere.
template <typename Visitor>
inline void forEachSphereShellCenter(const glm::dvec3& worldPositionMeters, double spacingMeters,
                                     double planetRadiusMeters, std::uint64_t seed, Visitor&& visitor) noexcept {
    const glm::dvec3 scaled = worldPositionMeters * (1.0 / spacingMeters);
    const auto baseX = static_cast<std::int64_t>(std::floor(scaled.x));
    const auto baseY = static_cast<std::int64_t>(std::floor(scaled.y));
    const auto baseZ = static_cast<std::int64_t>(std::floor(scaled.z));
    const double maximumShellOffset = spacingMeters * surfaceExplorer::glacialVolcanic::latticeShellHalfThicknessRatio;
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t hash =
                    hashLatticeCellThreeDimensional(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed);
                const glm::dvec3 rawPosition{
                    (static_cast<double>(baseX + offsetX) + surfaceExplorer::glacialVolcanic::latticeJitterMinimum +
                     surfaceExplorer::glacialVolcanic::latticeJitterSpan * extractHashUnitFloat(hash, 0U)) *
                        spacingMeters,
                    (static_cast<double>(baseY + offsetY) + surfaceExplorer::glacialVolcanic::latticeJitterMinimum +
                     surfaceExplorer::glacialVolcanic::latticeJitterSpan * extractHashUnitFloat(hash, 16U)) *
                        spacingMeters,
                    (static_cast<double>(baseZ + offsetZ) + surfaceExplorer::glacialVolcanic::latticeJitterMinimum +
                     surfaceExplorer::glacialVolcanic::latticeJitterSpan * extractHashUnitFloat(hash, 32U)) *
                        spacingMeters,
                };
                const double radialDistance = glm::length(rawPosition);
                if (!(radialDistance > 1.0) || std::abs(radialDistance - planetRadiusMeters) > maximumShellOffset) {
                    continue;
                }
                visitor(rawPosition * (planetRadiusMeters / radialDistance), hash);
            }
        }
    }
}

// Regularized chord distance r = sqrt(|p - center|^2 + reg^2) and pole-free radial direction unit vector with exact
// (east, north) derivatives for volcanic radial ribs and barranco gullies.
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

struct AlpineCirqueFieldAccumulation {
    DualScalar sumWeightFirst{};
    DualScalar sumWeightSecond{};
    DualScalar sumWeightThird{};
    DualScalar bowlSignal{};
    DualScalar tarnSignal{};
    DualScalar headwallSignal{};
};

[[nodiscard]] inline AlpineCirqueFieldAccumulation evaluateAlpineCirqueLatticeField(
    const WarpedSpatialPoint& worldPoint, double planetRadiusMeters, std::uint64_t seed) noexcept {
    using namespace surfaceExplorer::glacialVolcanic;
    const double inverseSupport = 1.0 / cirqueSupportRadiusMeters;
    const double inverseSupportSquared = inverseSupport * inverseSupport;
    const double maximumDistanceSquared = cirqueSupportRadiusMeters * cirqueSupportRadiusMeters;
    AlpineCirqueFieldAccumulation field{};
    forEachSphereShellCenter(
        worldPoint.value, cirqueLatticeSpacingMeters, planetRadiusMeters, seed ^ cirqueLatticeSeedSalt,
        [&](const glm::dvec3& centerMeters, std::uint64_t cellHash) noexcept {
            const glm::dvec3 offset = worldPoint.value - centerMeters;
            const double squaredDistance = glm::dot(offset, offset);
            if (squaredDistance >= maximumDistanceSquared) {
                return;
            }
            const double distance =
                std::sqrt(squaredDistance + cirqueCenterRegularizationMeters * cirqueCenterRegularizationMeters);
            const DualScalar proximity = evaluateCompactQuinticDecay(
                {squaredDistance * inverseSupportSquared,
                 {(2.0 * glm::dot(offset, worldPoint.eastDerivative)) * inverseSupportSquared,
                  (2.0 * glm::dot(offset, worldPoint.northDerivative)) * inverseSupportSquared}});
            const double depthVariance = 0.78 + 0.44 * extractHashUnitFloat(cellHash, 48U);
            const DualScalar squaredProximity = proximity * proximity;
            field.sumWeightFirst = field.sumWeightFirst + proximity;
            field.sumWeightSecond = field.sumWeightSecond + squaredProximity;
            field.sumWeightThird = field.sumWeightThird + squaredProximity * proximity;
            const DualScalar normalizedRadius{
                distance * inverseSupport,
                {(glm::dot(offset, worldPoint.eastDerivative) / distance) * inverseSupport,
                 (glm::dot(offset, worldPoint.northDerivative) / distance) * inverseSupport}};
            // Broad concave armchair floor transitioning through a steep 45-65 deg cirque headwall (u in [0.46, 0.82]).
            field.bowlSignal =
                field.bowlSignal + depthVariance * (1.0 - fluvial::smoothStep(0.46, 0.82, normalizedRadius));
            field.tarnSignal =
                field.tarnSignal + depthVariance * (1.0 - fluvial::smoothStep(0.08, 0.34, normalizedRadius));
            field.headwallSignal = field.headwallSignal + fluvial::smoothStep(0.44, 0.66, normalizedRadius) *
                                                              (1.0 - fluvial::smoothStep(0.70, 0.90, normalizedRadius));
        });
    return field;
}

} // namespace detail::glacialVolcanic
} // namespace derivean::engine::surfaceExplorer
