#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"

#include "surface-relief/fn/InternalVolcanicEdificeRelief.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::surfaceExplorer {
namespace {

using namespace detail::analyticalRelief;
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
    double volcanicConeWeight = 0.0;
    double volcanicCalderaWeight = 0.0;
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

} // namespace derivean::engine::surfaceExplorer
