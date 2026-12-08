#pragma once

#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"

// Evaluates post-step instantaneous diagnostic fluxes after surface equilibration and differentiation.
void evaluateTwoLayerAtmosphereDiagnosticsGpu(
    PlanetAtmosphereUniforms atmosphereUniforms,
    PlanetAtmosphereCellState atmosphereState,
    bool hasFluidColumn,
    float surfaceThermalEmissivity,
    float surfaceTemperatureKelvin,
    float spaceBackgroundTemperatureKelvin,
    bool applyLongwaveExchange,
    out float topOfAtmosphereOutgoingLongwaveFluxOut,
    out float surfaceNetLongwaveHeatingOut,
    out float surfaceSensibleHeatFluxOut
) {
    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float longwaveMassAbsorptionCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.x, 0.0);
    const float shortwaveMassAbsorptionCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.y, 0.0);
    const float sensibleHeatTransferCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.z, 0.0);
    const float minimumSurfaceWindSpeed = max(atmosphereUniforms.atmosphereOpticalParameters.w, 0.0);
    const float configuredMinimumTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    const float surfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);

    const float lowerLayerMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y);
    const float upperLayerMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w);
    const float lowerTemperature = atmosphereState.lowerLayerMomentumAndTemperature.w;
    const float upperTemperature = atmosphereState.upperLayerMomentumAndTemperature.w;

    topOfAtmosphereOutgoingLongwaveFluxOut = 0.0;
    surfaceNetLongwaveHeatingOut = 0.0;
    if (applyLongwaveExchange) {
        const TwoLayerOpticalPropertiesGpu opticalProperties = evaluateTwoLayerOpticalPropertiesGpu(
            lowerLayerMass, upperLayerMass, longwaveMassAbsorptionCoefficient, shortwaveMassAbsorptionCoefficient
        );
        const TwoLayerLongwaveFluxesGpu longwaveFluxes = evaluateTwoLayerLongwaveFluxesFromAnomaliesGpu(
            opticalProperties, hasFluidColumn ? surfaceThermalEmissivity : 0.0,
            hasFluidColumn ? computeStefanBoltzmannFluxAnomalyGpu(surfaceTemperatureKelvin, spaceBackgroundTemperatureKelvin) : 0.0,
            (lowerLayerMass > 0.0) ? computeStefanBoltzmannFluxAnomalyGpu(lowerTemperature, spaceBackgroundTemperatureKelvin) : 0.0,
            (upperLayerMass > 0.0) ? computeStefanBoltzmannFluxAnomalyGpu(upperTemperature, spaceBackgroundTemperatureKelvin) : 0.0
        );
        topOfAtmosphereOutgoingLongwaveFluxOut = longwaveFluxes.topOfAtmosphereNetOutgoingLongwaveWattsPerSquareMeter;
        surfaceNetLongwaveHeatingOut = hasFluidColumn ? longwaveFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter : 0.0;
    }

    const float sensibleHeatConductance = (hasFluidColumn && lowerLayerMass > 0.0)
        ? computeBulkSensibleHeatConductanceGpu(
              lowerLayerMass, upperLayerMass, atmosphereState.lowerLayerMomentumAndTemperature.xyz,
              lowerTemperature, specificHeatCapacity, specificGasConstant, surfaceGravity,
              sensibleHeatTransferCoefficient, minimumSurfaceWindSpeed, configuredMinimumTemperature
          )
        : 0.0;
    surfaceSensibleHeatFluxOut = sensibleHeatConductance * (surfaceTemperatureKelvin - lowerTemperature);
}
