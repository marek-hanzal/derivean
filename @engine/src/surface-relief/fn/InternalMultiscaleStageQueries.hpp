#pragma once

#include "regional-landscape/schema/RegionalLandscapeSample.hpp"
#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>

namespace derivean::engine::surfaceExplorer::detail {

[[nodiscard]] inline TectonicLandformQuery buildTectonicLandformQuery(
    const MultiscaleLandformReliefInputs& inputs, const ResolvedMultiscaleBaseContext& base,
    double macroElevationMeters, double referenceBaseElevationMeters, double elevationAboveWaterMeters,
    double liquidMassFraction, const glm::dvec2& macroGradientEastNorth) noexcept {
    const SurfaceProcessPointSample& processSample = base.processSample;
    return {
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .macroElevationMeters = macroElevationMeters - referenceBaseElevationMeters,
        .elevationAboveWaterMeters = elevationAboveWaterMeters,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .crustalThicknessMeters = static_cast<double>(processSample.crustalThicknessMeters),
        .deviatoricShearRatePerSecond = static_cast<double>(processSample.deviatoricShearRatePerSecond),
        .principalStrikeEast = static_cast<double>(processSample.principalStrikeEast),
        .principalStrikeNorth = static_cast<double>(processSample.principalStrikeNorth),
        .principalStrikeCoherence = static_cast<double>(processSample.principalStrikeCoherence),
        .scarpPolarityCrossStrike = static_cast<double>(processSample.scarpPolarityCrossStrike),
        .topographicGradientEast = macroGradientEastNorth.x,
        .topographicGradientNorth = macroGradientEastNorth.y,
    };
}

[[nodiscard]] inline GlacialAndVolcanicReliefQuery buildGlacialOrVolcanicReliefQuery(
    const MultiscaleLandformReliefInputs& inputs, const ResolvedMultiscaleBaseContext& base, double preElevationMeters,
    double macroElevationMeters, double baseLevelMeters, double liquidMassFraction,
    const glm::dvec2& preGradientEastNorth) noexcept {
    return {
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preElevationMeters = preElevationMeters,
        .macroBaseElevationMeters = macroElevationMeters,
        .waterSurfaceElevationMeters = baseLevelMeters,
        .wetWeightSum = base.wetWeightSum,
        .wetDomainWeight = base.wetDomainWeight,
        .environmentalLapseRateKelvinPerMeter = inputs.processFields->environmentalLapseRateKelvinPerMeter,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .preGradientEastNorth = preGradientEastNorth,
        .processSample = base.processSample,
    };
}

[[nodiscard]] inline FluvialCanyonQuery buildFluvialCanyonReliefQuery(
    const MultiscaleLandformReliefInputs& inputs, const ResolvedMultiscaleBaseContext& base,
    double preFluvialElevationMeters, double baseLevelMeters, double liquidMassFraction,
    const glm::dvec2& preFluvialGradientEastNorth, double aggradableLocalTectonicMeters,
    const glm::dvec2& aggradableLocalTectonicGradientEastNorth) noexcept {
    const SurfaceProcessPointSample& processSample = base.processSample;
    return {
        .unitDirection = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preFluvialElevationMeters = preFluvialElevationMeters,
        .waterSurfaceElevationMeters = baseLevelMeters,
        .hasNearbyWaterBaseLevel = base.hasNearbyWater,
        .preFluvialGradientEastNorth = preFluvialGradientEastNorth,
        .downhillFlowEastNorth = {processSample.downhillFlowEast, processSample.downhillFlowNorth},
        .useGradientFlowFallback = false,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .processSample = processSample,
        .hasSurfaceHydrosphere = inputs.processFields->hasSurfaceHydrosphere,
        .aggradableLocalTectonicMeters = aggradableLocalTectonicMeters,
        .aggradableLocalTectonicGradientEastNorth = aggradableLocalTectonicGradientEastNorth,
    };
}

[[nodiscard]] inline CoastalAndAeolianReliefQuery buildCoastalAndAeolianReliefQuery(
    const MultiscaleLandformReliefInputs& inputs, const ResolvedMultiscaleBaseContext& base,
    double preCoastalElevationMeters, double liquidMassFraction,
    const glm::dvec2& preCoastalGradientEastNorth) noexcept {
    const SurfaceProcessPointSample& processSample = base.processSample;
    return {
        .surfaceDirectionUnit = inputs.surfaceDirectionUnit,
        .planetRadiusMeters = inputs.planetRadiusMeters,
        .planetSeed = inputs.planetSeed,
        .preCoastalElevationMeters = preCoastalElevationMeters,
        .waterSurfaceElevationMeters = base.waterSurfaceElevationMeters,
        .preCoastalGradientEast = preCoastalGradientEastNorth.x,
        .preCoastalGradientNorth = preCoastalGradientEastNorth.y,
        .significantWaveHeightMeters = base.significantWaveHeightMeters,
        .wetDomainWeight = base.wetDomainWeight,
        .surfaceTemperatureKelvin = inputs.surfaceTemperatureKelvin,
        .liquidMassFraction = liquidMassFraction,
        .snowIceCover = static_cast<double>(processSample.equilibriumSnowIceFraction),
        .windEastMetersPerSecond = static_cast<double>(processSample.windEastMetersPerSecond),
        .windNorthMetersPerSecond = static_cast<double>(processSample.windNorthMetersPerSecond),
        .aerodynamicDragLengthMeters = static_cast<double>(processSample.aerodynamicDragLengthMeters),
        .hasNearbyWater = base.hasNearbyWater,
        .hasAtmosphere = inputs.processFields->hasAtmosphere,
        .process = processSample,
    };
}

[[nodiscard]] inline MultiscaleLandformEvaluation evaluateRegionalAndSurficialLandformRelief(
    const MultiscaleLandformReliefInputs& inputs, const ResolvedMultiscaleBaseContext& base,
    const regionalLandscape::RegionalLandscapeSample& regional, double macroElevationMeters,
    const glm::dvec2& macroGradientEastNorth, double liquidMassFraction, double& elevationMetersInOut) noexcept {
    const double preCoastalElevationMeters = macroElevationMeters + regional.elevationDeltaMeters;
    const glm::dvec2 preCoastalGradientEastNorth = macroGradientEastNorth + regional.gradientEastNorth;
    const CoastalAndAeolianLandformSample coastalAeolian =
        evaluateCoastalAndAeolianRelief(buildCoastalAndAeolianReliefQuery(
            inputs, base, preCoastalElevationMeters, liquidMassFraction, preCoastalGradientEastNorth));
    const bool coastalAeolianActive =
        coastalAeolian.elevationDeltaMeters != 0.0 || coastalAeolian.gradientEast != 0.0 ||
        coastalAeolian.gradientNorth != 0.0 || coastalAeolian.seaCliffExposureWeight > 0.0f ||
        coastalAeolian.exposedBedrockBoost > 0.0f || coastalAeolian.beachSandWeight > 0.0f ||
        coastalAeolian.shorePlatformWeight > 0.0f || coastalAeolian.duneSandWeight > 0.0f ||
        coastalAeolian.yardangScourWeight > 0.0f;
    if (!regional.applied && !coastalAeolianActive) {
        return {};
    }

    const double totalElevationDeltaMeters = regional.elevationDeltaMeters + coastalAeolian.elevationDeltaMeters;
    elevationMetersInOut = macroElevationMeters + totalElevationDeltaMeters;
    const glm::dvec2 coastalGradientEastNorth{coastalAeolian.gradientEast, coastalAeolian.gradientNorth};
    const double combinedSlopeMagnitude = glm::length(preCoastalGradientEastNorth + coastalGradientEastNorth);
    const auto smoothUnitStep = [](double lowerEdge, double upperEdge, double value) noexcept -> double {
        const double fraction = std::clamp((value - lowerEdge) / (upperEdge - lowerEdge), 0.0, 1.0);
        return fraction * fraction * (3.0 - 2.0 * fraction);
    };
    const float aridityDamping =
        inputs.processFields->hasSurfaceHydrosphere
            ? static_cast<float>(
                  0.85 *
                  smoothUnitStep(1.5, 5.0, std::clamp<double>(base.processSample.budykoAridityIndex, 0.0, 100.0)))
            : 1.0f;
    const double tectonicElevationDeltaMeters = regional.elevationDeltaMeters -
                                                regional.constructiveVolcanicDeltaMeters -
                                                regional.fluvialIncisionDeltaMeters - regional.glacialReliefDeltaMeters;
    const bool hasRegionalLakeSurface = regional.hasLakeSurface && std::isfinite(regional.lakeSurfaceElevationMeters) &&
                                        (regional.lakeSurfaceElevationMeters > elevationMetersInOut);
    const double regionalLakeWaterDepthMeters =
        hasRegionalLakeSurface ? std::max(0.0, regional.lakeSurfaceElevationMeters - elevationMetersInOut) : 0.0;
    return MultiscaleLandformEvaluation{
        .elevationDeltaMeters = totalElevationDeltaMeters,
        .tectonicElevationDeltaMeters = tectonicElevationDeltaMeters,
        .fluvialElevationDeltaMeters = regional.fluvialIncisionDeltaMeters,
        .glacialVolcanicElevationDeltaMeters =
            regional.constructiveVolcanicDeltaMeters + regional.glacialReliefDeltaMeters,
        .coastalAeolianElevationDeltaMeters = coastalAeolian.elevationDeltaMeters,
        .combinedSlopeMagnitude = combinedSlopeMagnitude,
        .preBenchSlopeMagnitude = combinedSlopeMagnitude,
        .exposedBedrockBoost =
            std::clamp(std::max({regional.exposedBedrockWeight, coastalAeolian.seaCliffExposureWeight,
                                 coastalAeolian.exposedBedrockBoost}),
                       0.0f, 1.0f),
        .canyonWallExposure =
            std::clamp(regional.valleyChannelWeight * regional.exposedBedrockWeight * 1.4f, 0.0f, 1.0f),
        .seaCliffExposureWeight = coastalAeolian.seaCliffExposureWeight,
        .talusApronWeight = std::clamp(regional.talusDepthMeters / 25.0f, 0.0f, 1.0f),
        .fractureBrecciaWeight = std::clamp(regional.faultFractureWeight, 0.0f, 1.0f),
        .riparianWetnessBoost = std::clamp(regional.valleyChannelWeight * (1.0f - aridityDamping), 0.0f, 1.0f),
        .alluvialFloorWeight = std::clamp(regional.sedimentAlluviumDepthMeters / 18.0f, 0.0f, 1.0f),
        .beachSandWeight = coastalAeolian.beachSandWeight,
        .shorePlatformWeight = coastalAeolian.shorePlatformWeight,
        .duneSandWeight = coastalAeolian.duneSandWeight,
        .yardangScourWeight = coastalAeolian.yardangScourWeight,
        .glacialCirqueWallWeight = std::clamp(regional.glacialTroughWeight, 0.0f, 1.0f),
        .glacialMoraineWeight = 0.0f,
        .volcanicConeWeight = std::clamp(regional.volcanicConeWeight, 0.0f, 1.0f),
        .volcanicCalderaWeight = std::clamp(regional.volcanicCalderaWeight, 0.0f, 1.0f),
        .sedimentaryBedResistance = std::clamp(regional.exposedBedrockResistance, 0.0f, 1.0f),
        .regionalDrainageAreaLog = regional.drainageAreaLog,
        .regionalSedimentAlluviumDepthMeters = regional.sedimentAlluviumDepthMeters,
        .regionalTalusDepthMeters = regional.talusDepthMeters,
        .regionalValleyChannelWeight = regional.valleyChannelWeight,
        .regionalFaultFractureWeight = regional.faultFractureWeight,
        .regionalLakeWaterDepthMeters = static_cast<float>(regionalLakeWaterDepthMeters),
        .regionalLakeSurfaceElevationMeters = hasRegionalLakeSurface ? regional.lakeSurfaceElevationMeters : 0.0,
        .hasRegionalLakeSurface = hasRegionalLakeSurface,
        .usedRegionalLandscapeSolver = regional.applied,
        .applied = true,
    };
}

} // namespace derivean::engine::surfaceExplorer::detail
