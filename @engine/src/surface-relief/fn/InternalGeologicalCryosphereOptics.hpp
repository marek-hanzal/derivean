#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline void applyRiparianAndTerrestrialCryosphereOptics(
    const GeologicalSurfaceOpticsQuery& query, double effectiveSlope, double flatness, double humidFactor,
    double runoffNormalized, double precipitationSupply, double evaporiteWeight, bool hasActiveRainfall,
    double snowPatchNoise, double snowPatchVisibility, glm::vec3& surfaceAlbedoInOut, double& surfaceRoughnessInOut,
    double& surfaceGrainScaleInOut, double& exposedBedrockStrataInOut, double& surfaceWetnessOut,
    double& snowIceCoverOut) noexcept {
    surfaceWetnessOut = 0.0;
    snowIceCoverOut = 0.0;
    if (!query.hasSurfaceHydrosphere || !hasActiveRainfall) {
        return;
    }

    const auto mixDouble = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };

    const double shoreSwashAvoidance =
        (query.hasNearbyWetBasin && query.heightAboveWaterlineMeters < 3.5)
            ? simulation::math::evaluateSmoothStep(0.5, 3.5, query.heightAboveWaterlineMeters)
            : 1.0;
    const double riparianWetness =
        std::clamp(riparianMaximumGroundWetness * humidFactor * (0.20 + 0.80 * runoffNormalized) *
                       (0.35 + 0.65 * flatness) * (1.0 - evaporiteWeight) * shoreSwashAvoidance,
                   0.0, riparianMaximumGroundWetness);
    if (riparianWetness > 1.0e-4) {
        surfaceAlbedoInOut = evaluateLeknerDorfWetRockAlbedoRgb(surfaceAlbedoInOut, riparianWetness * 0.65);
        surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, riparianDampSoilRoughness, riparianWetness);
        surfaceWetnessOut = riparianWetness;
    }

    const double baseLocalTemperatureKelvin =
        query.surfaceTemperatureKelvin - std::max(0.0, query.environmentalLapseRateKelvinPerMeter) *
                                             (query.localElevationMeters - query.macroBaseElevationMeters);
    const double patchTemperatureKelvin = baseLocalTemperatureKelvin - 2.2 * snowPatchNoise * snowPatchVisibility;
    const double warmValleyRetention = 1.0 - simulation::math::evaluateSmoothStep(273.5, 277.5, patchTemperatureKelvin);
    const double coldAltitudeSnow =
        (1.0 - simulation::math::evaluateSmoothStep(snowAltitudeCoolingLowerKelvin, snowAltitudeCoolingUpperKelvin,
                                                    patchTemperatureKelvin)) *
        precipitationSupply;
    const double rawSnowCover = std::max(
        std::clamp(static_cast<double>(query.process.equilibriumSnowIceFraction), 0.0, 1.0) * warmValleyRetention,
        coldAltitudeSnow);
    const double slopeSnowRetention =
        1.0 - simulation::math::evaluateSmoothStep(snowSheddingSlopeLowerGradient, snowSheddingSlopeUpperGradient,
                                                   effectiveSlope);
    const double waterlineSnowTaper =
        (query.hasNearbyWetBasin && query.wetDomainWeight > 0.0)
            ? simulation::math::evaluateSmoothStep(0.0, 0.6, query.heightAboveWaterlineMeters)
            : 1.0;
    const double baseSnowCover = std::clamp(rawSnowCover * slopeSnowRetention * waterlineSnowTaper, 0.0, 1.0);
    if (!(baseSnowCover > 1.0e-4)) {
        return;
    }

    const double glacierFraction = std::clamp(static_cast<double>(query.process.equilibriumGlacierFraction), 0.0, 1.0);
    double snowIceCover = baseSnowCover;
    if (snowPatchVisibility > 1.0e-4) {
        const double windSpeed = std::max(0.0, static_cast<double>(query.process.windSpeedTenMetersPerSecond));
        const double windScourStrength = simulation::math::evaluateSmoothStep(5.5, 13.5, windSpeed);
        const double coldThermalMargin = simulation::math::evaluateSmoothStep(245.0, 268.0, baseLocalTemperatureKelvin);
        const double effectiveWindScour =
            windScourStrength * (1.0 - 0.75 * glacierFraction) * (0.25 + 0.75 * coldThermalMargin);
        const double driftOffset = 0.24 * snowPatchNoise * (1.0 - 0.42 * baseSnowCover);
        const double windScourLoss = 0.65 * effectiveWindScour * std::max(0.0, 0.45 - snowPatchNoise);
        const double windDriftGain = 0.14 * effectiveWindScour * std::max(0.0, snowPatchNoise);
        const double modulatedSnow = std::clamp(baseSnowCover + driftOffset - windScourLoss + windDriftGain, 0.0, 1.0);
        const double sharpenedSnow = simulation::math::evaluateSmoothStep(0.28, 0.72, modulatedSnow);
        snowIceCover = std::clamp(mixDouble(baseSnowCover, sharpenedSnow, snowPatchVisibility), 0.0, 1.0);
    }
    if (!(snowIceCover > 1.0e-4)) {
        return;
    }

    const double blueIceShare = std::clamp(
        glacierFraction * (0.08 + 0.70 * simulation::math::evaluateSmoothStep(0.15, 0.60, effectiveSlope)), 0.0, 0.78);
    const glm::vec3 cryosphereAlbedo =
        glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb, static_cast<float>(blueIceShare));
    const double cryosphereRoughness =
        mixDouble(alpineFineSnowpackRoughness, compactedGlacialBlueIceRoughness, blueIceShare);
    const double cryosphereGrainScale =
        mixDouble(alpineFineSnowpackGrainScale, compactedGlacialBlueIceGrainScale, blueIceShare);

    surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, cryosphereAlbedo, static_cast<float>(snowIceCover));
    surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, cryosphereRoughness, snowIceCover);
    surfaceGrainScaleInOut = mixDouble(surfaceGrainScaleInOut, cryosphereGrainScale, snowIceCover);
    exposedBedrockStrataInOut *= (1.0 - 0.90 * snowIceCover);
    surfaceWetnessOut *= (1.0 - snowIceCover);
    snowIceCoverOut = snowIceCover;
}

} // namespace derivean::engine::surfaceExplorer::detail
