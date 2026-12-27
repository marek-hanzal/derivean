#pragma once

#include "surface-relief/fn/EvaluateCoastalAndAeolianRelief.hpp"
#include "surface-relief/fn/EvaluateFluvialCanyonAndTalusRelief.hpp"
#include "surface-relief/fn/EvaluateGlacialAndVolcanicRelief.hpp"
#include "surface-relief/fn/EvaluateMultiscaleLandformRelief.hpp"
#include "surface-relief/fn/EvaluateTectonicMountainRelief.hpp"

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

} // namespace derivean::engine::surfaceExplorer::detail
