#pragma once

#include "math/fn/Smoothstep.hpp"
#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/schema/GeologicalSurfaceOpticsQuery.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer::detail {

inline void applyRiparianAndTerrestrialCryosphereOptics(
    const GeologicalSurfaceOpticsQuery& query, double effectiveSlope, double flatness, double humidFactor,
    double runoffNormalized, double precipitationSupply, double evaporiteWeight, bool hasActiveRainfall,
    double snowPatchNoise, double snowPatchVisibility, glm::vec3& surfaceAlbedoInOut, double& surfaceRoughnessInOut,
    double& surfaceGrainScaleInOut, double& exposedBedrockStrataInOut, double& surfaceWetnessOut,
    double& snowIceCoverOut, double& glacialBlueIceFractionOut, double borealCanopySnowMaskFraction = 0.0) noexcept {
    surfaceWetnessOut = 0.0;
    snowIceCoverOut = 0.0;
    glacialBlueIceFractionOut = 0.0;
    const double riparianBoost = std::clamp(static_cast<double>(query.landform.riparianWetnessBoost), 0.0, 1.0);
    if (!query.hasSurfaceHydrosphere || (!hasActiveRainfall && !(riparianBoost > 1.0e-4))) {
        return;
    }

    const auto mixDouble = [](double first, double second, double weight) noexcept -> double {
        return first + weight * (second - first);
    };

    const double shoreSwashAvoidance =
        (query.hasNearbyWetBasin && query.heightAboveWaterlineMeters < 3.5)
            ? simulation::math::evaluateSmoothStep(0.5, 3.5, query.heightAboveWaterlineMeters)
            : 1.0;
    const double baseRiparianWetness =
        hasActiveRainfall ? std::clamp(riparianMaximumGroundWetness * humidFactor * (0.20 + 0.80 * runoffNormalized) *
                                           (0.35 + 0.65 * flatness) * (1.0 - evaporiteWeight) * shoreSwashAvoidance,
                                       0.0, riparianMaximumGroundWetness)
                          : 0.0;
    const double streamBedWetness = 0.65 * riparianBoost * (1.0 - evaporiteWeight) * shoreSwashAvoidance;
    const double riparianWetness = std::clamp(std::max(baseRiparianWetness, streamBedWetness), 0.0, 0.65);
    if (riparianWetness > 1.0e-4) {
        const double darkeningStrength = std::clamp(riparianWetness * (0.65 + 0.25 * riparianBoost), 0.0, 0.85);
        const double targetWetRoughness = mixDouble(riparianDampSoilRoughness, 0.24, riparianBoost);
        surfaceAlbedoInOut = evaluateLeknerDorfWetRockAlbedoRgb(surfaceAlbedoInOut, darkeningStrength);
        surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, targetWetRoughness, riparianWetness);
        surfaceWetnessOut = riparianWetness;
    }
    if (!hasActiveRainfall) {
        return;
    }

    const double subCellReliefAboveMacroMeters =
        std::max(0.0, query.localElevationMeters - query.macroBaseElevationMeters);
    const double baseLocalTemperatureKelvin =
        query.surfaceTemperatureKelvin -
        std::max(0.0, query.environmentalLapseRateKelvinPerMeter) * subCellReliefAboveMacroMeters;
    const double patchTemperatureKelvin = baseLocalTemperatureKelvin - 2.2 * snowPatchNoise * snowPatchVisibility;
    const double warmValleyRetention = 1.0 - simulation::math::evaluateSmoothStep(273.5, 277.5, patchTemperatureKelvin);
    const double coldAltitudeSnow =
        (1.0 - simulation::math::evaluateSmoothStep(snowAltitudeCoolingLowerKelvin, snowAltitudeCoolingUpperKelvin,
                                                    patchTemperatureKelvin)) *
        precipitationSupply;
    const double rawSnowCover = std::max(
        std::clamp(static_cast<double>(query.process.equilibriumSnowIceFraction), 0.0, 1.0) * warmValleyRetention,
        coldAltitudeSnow);
    // Anti-alias sub-Nyquist ~10 m stratigraphic caprock bench risers strictly for optical snow shedding on coarse
    // chunks (filterWidthMeters > 1.5 m) while keeping fine <= 16 m snow ledges and real steep alpine cliffs sharp.
    double snowSheddingSlope = effectiveSlope;
    if (query.landform.applied && query.landform.preBenchSlopeMagnitude >= 0.0 &&
        std::isfinite(query.landform.preBenchSlopeMagnitude)) {
        const double benchSlopeResolveWeight =
            1.0 - simulation::math::evaluateSmoothStep(1.5, 4.5, query.filterWidthMeters);
        if (benchSlopeResolveWeight < 1.0) {
            snowSheddingSlope =
                mixDouble(query.landform.preBenchSlopeMagnitude, effectiveSlope, benchSlopeResolveWeight);
        }
    }
    const double slopeSnowRetention =
        1.0 - simulation::math::evaluateSmoothStep(snowSheddingSlopeLowerGradient, snowSheddingSlopeUpperGradient,
                                                   snowSheddingSlope);
    // Wind-scoured convex alpine ridges, arêtes, and cirque headwalls shed snow off jagged bedrock ribs while gentle
    // alpine bowls and benches (slope <= 0.46) retain full snowpack. Uses anti-aliased snowSheddingSlope for coarse AA.
    const double convexRidgeCurvature = simulation::math::evaluateSmoothStep(
        alpineConvexRidgeLaplacianLowerPerMeter, alpineConvexRidgeLaplacianUpperPerMeter,
        std::max(0.0, -static_cast<double>(query.process.topographicLaplacianPerMeter)));
    const double exposedAlpineCrestSignal =
        std::clamp(std::max({static_cast<double>(query.landform.exposedBedrockBoost),
                             static_cast<double>(query.landform.glacialCirqueWallWeight), 0.75 * convexRidgeCurvature}),
                   0.0, 1.0);
    const double crestScourSlopeFactor = simulation::math::evaluateSmoothStep(
        alpineCrestScourSlopeLowerGradient, alpineCrestScourSlopeUpperGradient, snowSheddingSlope);
    const double alpineCrestScourExposure = exposedAlpineCrestSignal * crestScourSlopeFactor;
    const double crestSnowRetention = 1.0 - 0.35 * alpineCrestScourExposure;
    const double warmShoreWaterlineGate =
        simulation::math::evaluateSmoothStep(266.0, 273.5, baseLocalTemperatureKelvin);
    const double rawWaterlineSnowTaper =
        (query.hasNearbyWetBasin && query.wetDomainWeight > 0.0)
            ? simulation::math::evaluateSmoothStep(0.0, 0.6, query.heightAboveWaterlineMeters)
            : 1.0;
    const double waterlineSnowTaper = mixDouble(1.0, rawWaterlineSnowTaper, warmShoreWaterlineGate);
    const double baseSnowCover =
        std::clamp(rawSnowCover * slopeSnowRetention * crestSnowRetention * waterlineSnowTaper, 0.0, 1.0);
    if (!(baseSnowCover > 1.0e-4)) {
        return;
    }

    const double elevationAboveSeaLevelMeters =
        std::isfinite(query.seaLevelElevationMeters)
            ? std::max(0.0, query.localElevationMeters - query.seaLevelElevationMeters)
            : std::max(0.0, query.localElevationMeters);
    const double alpineGlacierFraction =
        (1.0 - simulation::math::evaluateSmoothStep(254.0, 266.0, baseLocalTemperatureKelvin)) * precipitationSupply *
        simulation::math::evaluateSmoothStep(1'000.0, 2'500.0, elevationAboveSeaLevelMeters);
    const double glacierFraction = std::clamp(
        std::max(static_cast<double>(query.process.equilibriumGlacierFraction), alpineGlacierFraction), 0.0, 1.0);
    double snowIceCover = baseSnowCover;
    if (snowPatchVisibility > 1.0e-4) {
        const double windSpeed = std::max(0.0, static_cast<double>(query.process.windSpeedTenMetersPerSecond));
        const double windScourStrength = simulation::math::evaluateSmoothStep(5.5, 13.5, windSpeed);
        const double coldThermalMargin = simulation::math::evaluateSmoothStep(245.0, 268.0, baseLocalTemperatureKelvin);
        const double ambientWindScour =
            windScourStrength * (1.0 - 0.75 * glacierFraction) * (0.25 + 0.75 * coldThermalMargin);
        const double effectiveWindScour =
            std::max(ambientWindScour, 0.85 * alpineCrestScourExposure * (0.50 + 0.50 * windScourStrength));
        const double driftOffset = 0.24 * snowPatchNoise * (1.0 - 0.42 * baseSnowCover);
        const double windScourLoss = 0.72 * effectiveWindScour * std::max(0.0, 0.48 - snowPatchNoise);
        const double windDriftGain = 0.16 * effectiveWindScour * std::max(0.0, snowPatchNoise);
        const double modulatedSnow = std::clamp(baseSnowCover + driftOffset - windScourLoss + windDriftGain, 0.0, 1.0);
        const double sharpenedSnow = simulation::math::evaluateSmoothStep(0.28, 0.72, modulatedSnow);
        snowIceCover = std::clamp(mixDouble(baseSnowCover, sharpenedSnow, snowPatchVisibility), 0.0, 1.0);
    }
    if (!(snowIceCover > 1.0e-4)) {
        return;
    }

    const double blueIceShare = std::clamp(
        glacierFraction * (0.22 + 0.56 * simulation::math::evaluateSmoothStep(0.15, 0.60, effectiveSlope)), 0.0, 0.78);
    glm::vec3 cryosphereAlbedo =
        glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb, static_cast<float>(blueIceShare));
    double cryosphereRoughness = mixDouble(alpineFineSnowpackRoughness, compactedGlacialBlueIceRoughness, blueIceShare);
    const double cryosphereGrainScale =
        mixDouble(alpineFineSnowpackGrainScale, compactedGlacialBlueIceGrainScale, blueIceShare);
    if (borealCanopySnowMaskFraction > 1.0e-4) {
        // Betts (2000) / Bonan (2008): boreal woody crowns darken partial snow cover while deep ice sheets stay bright.
        const double canopySnowMasking =
            std::clamp(borealCanopySnowMaskFraction * (1.0 - 0.85 * glacierFraction) *
                           (1.0 - 0.55 * simulation::math::evaluateSmoothStep(0.65, 0.98, snowIceCover)),
                       0.0, 1.0);
        cryosphereAlbedo =
            glm::mix(cryosphereAlbedo, borealConiferCanopyAlbedoRgb, static_cast<float>(0.48 * canopySnowMasking));
        cryosphereRoughness = mixDouble(cryosphereRoughness, vegetationGroundcoverRoughness, 0.45 * canopySnowMasking);
    }

    surfaceAlbedoInOut = glm::mix(surfaceAlbedoInOut, cryosphereAlbedo, static_cast<float>(snowIceCover));
    surfaceRoughnessInOut = mixDouble(surfaceRoughnessInOut, cryosphereRoughness, snowIceCover);
    surfaceGrainScaleInOut = mixDouble(surfaceGrainScaleInOut, cryosphereGrainScale, snowIceCover);
    exposedBedrockStrataInOut *= (1.0 - 0.90 * snowIceCover);
    surfaceWetnessOut *= (1.0 - snowIceCover);
    snowIceCoverOut = snowIceCover;
    glacialBlueIceFractionOut = blueIceShare;
}

} // namespace derivean::engine::surfaceExplorer::detail
