#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"

#include "surface-relief/fn/InternalGlacialLandformRelief.hpp"
#include "surface-relief/fn/InternalVolcanicEdificeRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail::fluvial;
using namespace detail::glacialVolcanic;
using namespace glacialVolcanic;

[[nodiscard]] float clampUnitFloat(double value) noexcept {
    return static_cast<float>(std::clamp(value, 0.0, 1.0));
}

[[nodiscard]] double evaluateValidSolidCrustMask(const GlacialAndVolcanicReliefQuery& query) noexcept {
    if (!std::isfinite(query.surfaceTemperatureKelvin) || !std::isfinite(query.liquidMassFraction) ||
        !std::isfinite(query.preElevationMeters) || !std::isfinite(query.planetRadiusMeters) ||
        !(query.planetRadiusMeters > 0.0) || !(glm::dot(query.unitDirection, query.unitDirection) > 1.0e-12) ||
        query.surfaceTemperatureKelvin >= moltenTemperatureUpperKelvin ||
        query.liquidMassFraction >= moltenLiquidUpperFraction) {
        return 0.0;
    }
    return (1.0 -
            smoothStep(moltenTemperatureLowerKelvin, moltenTemperatureUpperKelvin, query.surfaceTemperatureKelvin)) *
           (1.0 - smoothStep(moltenLiquidLowerFraction, moltenLiquidUpperFraction, query.liquidMassFraction));
}

} // namespace

GlacialAndVolcanicReliefSample evaluateConstructiveVolcanicRelief(const GlacialAndVolcanicReliefQuery& query) noexcept {
    if (!isConstructiveVolcanicReliefPotentiallyActive(query.processSample)) {
        return {};
    }
    const double solidMask = evaluateValidSolidCrustMask(query);
    if (!(solidMask > 0.0)) {
        return {};
    }
    const double radiusMeters = std::max(query.planetRadiusMeters, 10'000.0);
    const SphericalTangentFrame frame = buildSphericalTangentFrame(query.unitDirection, radiusMeters);
    const WarpedSpatialPoint worldPoint{frame.normalUnit * radiusMeters, frame.eastUnit, frame.northUnit};
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : defaultSeed;
    double volcanicConeWeight = 0.0, volcanicCalderaWeight = 0.0;
    const DualScalar finalDelta =
        solidMask * evaluateConstructiveVolcanicEdifices(query, frame, worldPoint, radiusMeters, seed,
                                                         volcanicConeWeight, volcanicCalderaWeight);
    const bool active = finalDelta.value != 0.0 ||
                        glm::dot(finalDelta.gradientEastNorth, finalDelta.gradientEastNorth) > 0.0 ||
                        volcanicConeWeight > 0.0 || volcanicCalderaWeight > 0.0;
    if (!active) {
        return {};
    }
    return {.elevationDeltaMeters = finalDelta.value,
            .analyticalGradientEastNorth = finalDelta.gradientEastNorth,
            .exposedBedrockBoost =
                clampUnitFloat(std::max(0.85 * volcanicCalderaWeight, 0.45 * volcanicConeWeight) * solidMask),
            .volcanicConeWeight = clampUnitFloat(volcanicConeWeight * solidMask),
            .volcanicCalderaWeight = clampUnitFloat(volcanicCalderaWeight * solidMask),
            .applied = true};
}

GlacialAndVolcanicReliefSample evaluateGlacialLandformRelief(const GlacialAndVolcanicReliefQuery& query) noexcept {
    if (!isGlacialLandformReliefPotentiallyActive(query.processSample)) {
        return {};
    }
    const double solidMask = evaluateValidSolidCrustMask(query);
    if (!(solidMask > 0.0)) {
        return {};
    }
    const double glacialMask =
        std::max(smoothStep(0.01, 0.15, std::clamp<double>(query.processSample.equilibriumGlacierFraction, 0.0, 1.0)),
                 smoothStep(glacialErosionActivationLowerMeters, glacialErosionActivationUpperMeters,
                            std::max<double>(0.0, query.processSample.glacialErosionDepthMeters)));
    if (!(glacialMask > 0.0)) {
        return {};
    }
    const double radiusMeters = std::max(query.planetRadiusMeters, 10'000.0);
    const SphericalTangentFrame frame = buildSphericalTangentFrame(query.unitDirection, radiusMeters);
    const WarpedSpatialPoint worldPoint{frame.normalUnit * radiusMeters, frame.eastUnit, frame.northUnit};
    const std::uint64_t seed = query.planetSeed != 0U ? query.planetSeed : defaultSeed;
    double cirqueWallWeight = 0.0, moraineWeight = 0.0;
    const DualScalar totalDelta =
        evaluateAlpineCirquesAretesAndHorns(query, worldPoint, radiusMeters, glacialMask, seed, cirqueWallWeight) +
        evaluateDrownedFjordsAndMoraines(query, frame, worldPoint, seed, cirqueWallWeight, moraineWeight);
    const DualScalar finalDelta = solidMask * totalDelta;
    const bool active = finalDelta.value != 0.0 ||
                        glm::dot(finalDelta.gradientEastNorth, finalDelta.gradientEastNorth) > 0.0 ||
                        cirqueWallWeight > 0.0 || moraineWeight > 0.0;
    if (!active) {
        return {};
    }
    return {.elevationDeltaMeters = finalDelta.value,
            .analyticalGradientEastNorth = finalDelta.gradientEastNorth,
            .exposedBedrockBoost = clampUnitFloat(0.90 * cirqueWallWeight * solidMask),
            .glacialCirqueWallWeight = clampUnitFloat(cirqueWallWeight * solidMask),
            .glacialMoraineWeight = clampUnitFloat(moraineWeight * solidMask),
            .applied = true};
}

GlacialAndVolcanicReliefSample evaluateGlacialAndVolcanicRelief(const GlacialAndVolcanicReliefQuery& query) noexcept {
    if (!isGlacialOrVolcanicReliefPotentiallyActive(query.processSample)) {
        return {};
    }
    const GlacialAndVolcanicReliefSample volcanic = evaluateConstructiveVolcanicRelief(query);
    GlacialAndVolcanicReliefQuery glacialQuery = query;
    if (volcanic.applied) {
        glacialQuery.preElevationMeters += volcanic.elevationDeltaMeters;
        glacialQuery.preGradientEastNorth += volcanic.analyticalGradientEastNorth;
    }
    const GlacialAndVolcanicReliefSample glacial = evaluateGlacialLandformRelief(glacialQuery);
    if (!volcanic.applied && !glacial.applied) {
        return {};
    }
    return {.elevationDeltaMeters = volcanic.elevationDeltaMeters + glacial.elevationDeltaMeters,
            .analyticalGradientEastNorth = volcanic.analyticalGradientEastNorth + glacial.analyticalGradientEastNorth,
            .exposedBedrockBoost = std::max(volcanic.exposedBedrockBoost, glacial.exposedBedrockBoost),
            .glacialCirqueWallWeight = glacial.glacialCirqueWallWeight,
            .glacialMoraineWeight = glacial.glacialMoraineWeight,
            .volcanicConeWeight = volcanic.volcanicConeWeight,
            .volcanicCalderaWeight = volcanic.volcanicCalderaWeight,
            .applied = true};
}

} // namespace derivean::engine::surfaceExplorer
