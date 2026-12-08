#pragma once

#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/DryConvectiveAdjustment.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereLinearSolver.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereSubstepNewton.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"

// Advances one SCVT column across deltaSeconds with exact closed-form exponential transfer when
// radiation is disabled, or adaptive-substep implicit 3x3 radiative-convective balance otherwise.
void advanceTwoLayerAtmosphereColumnGpu(
    PlanetAtmosphereUniforms atmosphereUniforms,
    GpuMaterialParameters thermodynamicMaterial,
    GpuMaterialParameters opticalMaterialWithoutPhaseTransition,
    float surfaceFluidDepthMeters,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    float incidentSolarFluxWattsPerSquareMeter,
    bool applyLongwaveExchange,
    float spaceBackgroundTemperatureKelvin,
    float minimumSurfaceEnthalpy,
    float maximumSurfaceEnthalpy,
    float deltaSeconds,
    uint maximumSubstepCount,
    inout float surfaceEnthalpyHigh,
    inout float surfaceEnthalpyLow,
    inout PlanetAtmosphereCellState atmosphereState,
    out float meanTopOfAtmosphereAbsorbedShortwaveFluxOut
) {
    meanTopOfAtmosphereAbsorbedShortwaveFluxOut = 0.0;
    const float specificHeatCapacity = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float poissonExponent = max(atmosphereUniforms.atmosphereFlagsAndThermodynamics.w, 0.0);
    const float longwaveMassAbsorptionCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.x, 0.0);
    const float shortwaveMassAbsorptionCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.y, 0.0);
    const float sensibleHeatTransferCoefficient = max(atmosphereUniforms.atmosphereOpticalParameters.z, 0.0);
    const float minimumSurfaceWindSpeed = max(atmosphereUniforms.atmosphereOpticalParameters.w, 0.0);
    const bool enableDryConvectiveAdjustment = (atmosphereUniforms.atmosphereConvectionAndBounds.x > 0.5);
    const float convectiveAdjustmentTimescaleSeconds = atmosphereUniforms.atmosphereConvectionAndBounds.y;
    const float configuredMinimumTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    const float effectiveMinimumTemperature = min(configuredMinimumTemperature, max(spaceBackgroundTemperatureKelvin, 0.0));
    const float maximumAtmosphereTemperature = max(atmosphereUniforms.atmosphereConvectionAndBounds.w, effectiveMinimumTemperature);
    const float surfaceGravity = max(atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);

    const float lowerLayerMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.x + atmosphereState.layerColumnMassDoubleSingle.y);
    const float upperLayerMass = max(0.0, atmosphereState.layerColumnMassDoubleSingle.z + atmosphereState.layerColumnMassDoubleSingle.w);
    const float lowerLayerHeatCapacity = lowerLayerMass * specificHeatCapacity;
    const float upperLayerHeatCapacity = upperLayerMass * specificHeatCapacity;
    if (deltaSeconds <= 0.0 || (lowerLayerHeatCapacity <= 0.0 && upperLayerHeatCapacity <= 0.0)) {
        return;
    }

    float lowerLayerEnthalpyHigh = atmosphereState.layerEnthalpyDoubleSingle.x;
    float lowerLayerEnthalpyLow = atmosphereState.layerEnthalpyDoubleSingle.y;
    float upperLayerEnthalpyHigh = atmosphereState.layerEnthalpyDoubleSingle.z;
    float upperLayerEnthalpyLow = atmosphereState.layerEnthalpyDoubleSingle.w;
    float cumulativeRadiatedHigh = atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.x;
    float cumulativeRadiatedLow = atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.y;
    float cumulativeAbsorbedSolarHigh = atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.z;
    float cumulativeAbsorbedSolarLow = atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger.w;

    const float exnerPressureRatio = computeAtmosphereExnerPressureRatioGpu(lowerLayerMass, upperLayerMass, poissonExponent);
    const float minimumLowerEnthalpy = lowerLayerHeatCapacity * effectiveMinimumTemperature;
    const float maximumLowerEnthalpy = lowerLayerHeatCapacity * maximumAtmosphereTemperature;
    const float minimumUpperEnthalpy = upperLayerHeatCapacity * effectiveMinimumTemperature;
    const float maximumUpperEnthalpy = upperLayerHeatCapacity * maximumAtmosphereTemperature;
    const float clampedIncidentSolar = max(incidentSolarFluxWattsPerSquareMeter, 0.0);

    if (!applyLongwaveExchange && clampedIncidentSolar <= 0.0) {
        const bool sensibleActive = (surfaceFluidDepthMeters > 0.0) && (lowerLayerHeatCapacity > 0.0) && (sensibleHeatTransferCoefficient > 0.0);
        const bool convectiveActive = enableDryConvectiveAdjustment && (lowerLayerHeatCapacity > 0.0) && (upperLayerHeatCapacity > 0.0);
        const uint nonRadiativeSubsteps = (sensibleActive && convectiveActive && maximumSubstepCount > 1u)
            ? min(maximumSubstepCount, 8u)
            : 1u;
        const float substepSeconds = deltaSeconds / float(nonRadiativeSubsteps);

        for (uint substepIndex = 0u; substepIndex < nonRadiativeSubsteps; ++substepIndex) {
            if (sensibleActive) {
                float surfaceTemperature = 0.0;
                float surfaceSlope = 0.0;
                evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
                    (surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceFluidDepthMeters,
                    thermodynamicMaterial, surfaceTemperature, surfaceSlope
                );
                const float lowerTemperature = max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0);
                const float sensibleHeatConductance = computeBulkSensibleHeatConductanceGpu(
                    lowerLayerMass, upperLayerMass, atmosphereState.lowerLayerMomentumAndTemperature.xyz,
                    lowerTemperature, specificHeatCapacity, specificGasConstant, surfaceGravity,
                    sensibleHeatTransferCoefficient, minimumSurfaceWindSpeed, configuredMinimumTemperature
                );
                applyClosedFormSensibleHeatExchangeGpu(
                    sensibleHeatConductance, surfaceTemperature, surfaceSlope, surfaceFluidDepthMeters,
                    thermodynamicMaterial.densityAndThermodynamics.x, thermodynamicMaterial.heatCapacityAndConductivity.x,
                    thermodynamicMaterial.heatCapacityAndConductivity.y, minimumSurfaceEnthalpy, maximumSurfaceEnthalpy,
                    lowerLayerHeatCapacity, lowerTemperature, minimumLowerEnthalpy, maximumLowerEnthalpy,
                    substepSeconds, surfaceEnthalpyHigh, surfaceEnthalpyLow, lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow
                );
            }
            if (convectiveActive) {
                applyClosedFormDryConvectiveAdjustmentGpu(
                    lowerLayerMass, upperLayerMass, specificHeatCapacity, exnerPressureRatio,
                    convectiveAdjustmentTimescaleSeconds, minimumLowerEnthalpy, maximumUpperEnthalpy,
                    substepSeconds, lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, upperLayerEnthalpyHigh, upperLayerEnthalpyLow
                );
            }
        }
    } else {
        const TwoLayerOpticalPropertiesGpu opticalProperties = evaluateTwoLayerOpticalPropertiesGpu(
            lowerLayerMass, upperLayerMass, longwaveMassAbsorptionCoefficient, shortwaveMassAbsorptionCoefficient
        );
        const uint clampedMaximumSubsteps = max(maximumSubstepCount, 1u);
        const float surfaceVolumetricHeatCapacity =
            thermodynamicMaterial.densityAndThermodynamics.x * thermodynamicMaterial.heatCapacityAndConductivity.x;
        const bool hasFluidColumn = (surfaceFluidDepthMeters > 0.0) && (surfaceVolumetricHeatCapacity > 0.0);

        float remainingSeconds = deltaSeconds;
        float totalCreditedSolarJoules = 0.0;

        for (uint substepIndex = 0u; substepIndex < clampedMaximumSubsteps && remainingSeconds > 0.0; ++substepIndex) {
            const float currentSurfaceSpecificEnthalpy = hasFluidColumn ? ((surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceFluidDepthMeters) : 0.0;
            float surfaceAlbedo = 1.0;
            float surfaceThermalEmissivity = 0.0;
            resolveAtmosphereSurfaceOpticalPropertiesGpu(
                currentSurfaceSpecificEnthalpy, thermodynamicMaterial, opticalMaterialWithoutPhaseTransition,
                liquidSurfaceAlbedo, solidSurfaceAlbedo, liquidThermalEmissivity, solidThermalEmissivity,
                hasFluidColumn, surfaceAlbedo, surfaceThermalEmissivity
            );

            float substepSeconds = remainingSeconds;
            if (substepIndex + 1u < clampedMaximumSubsteps) {
                float currentSurfaceTemperature = 0.0;
                float currentSurfaceSlope = 1.0;
                if (hasFluidColumn) {
                    evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
                        currentSurfaceSpecificEnthalpy, thermodynamicMaterial, currentSurfaceTemperature, currentSurfaceSlope
                    );
                }
                const float currentLowerTemperature = (lowerLayerHeatCapacity > 0.0) ? max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0) : 0.0;
                const float currentUpperTemperature = (upperLayerHeatCapacity > 0.0) ? max((upperLayerEnthalpyHigh + upperLayerEnthalpyLow) / upperLayerHeatCapacity, 0.0) : 0.0;
                const float peakTemperature = max(currentSurfaceTemperature, max(currentLowerTemperature, currentUpperTemperature));
                const float radiativeRateScale = applyLongwaveExchange
                    ? (4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * peakTemperature * peakTemperature * peakTemperature)
                    : 0.0;
                const float surfaceCapacity = hasFluidColumn ? (surfaceVolumetricHeatCapacity * surfaceFluidDepthMeters) : 0.0;
                const float minimumCapacity = (lowerLayerHeatCapacity > 0.0 && upperLayerHeatCapacity > 0.0)
                    ? min(lowerLayerHeatCapacity, upperLayerHeatCapacity)
                    : max(lowerLayerHeatCapacity, upperLayerHeatCapacity);
                const float dimensionlessStiffness = (minimumCapacity > 0.0) ? ((radiativeRateScale * remainingSeconds) / minimumCapacity) : 0.0;
                if (dimensionlessStiffness > 0.25) {
                    const uint remainingSlots = clampedMaximumSubsteps - substepIndex;
                    float candidateStep = remainingSeconds / float(remainingSlots);
                    if (hasFluidColumn && surfaceCapacity > 0.0 && radiativeRateScale > 0.0 && substepIndex < (clampedMaximumSubsteps / 2u)) {
                        const float surfaceCoolingScale = (0.35 * surfaceCapacity) / radiativeRateScale;
                        candidateStep = min(candidateStep, max(surfaceCoolingScale, remainingSeconds * 1.0e-3));
                    }
                    substepSeconds = min(remainingSeconds, candidateStep);
                }
            }

            TwoLayerSubstepContextGpu context;
            context.atmosphereUniforms = atmosphereUniforms;
            context.opticalProperties = opticalProperties;
            context.thermodynamicMaterial = thermodynamicMaterial;
            context.surfaceFluidDepthMeters = surfaceFluidDepthMeters;
            context.surfaceAlbedo = surfaceAlbedo;
            context.surfaceThermalEmissivity = surfaceThermalEmissivity;
            context.incidentSolarFluxWattsPerSquareMeter = clampedIncidentSolar;
            context.applyLongwaveExchange = applyLongwaveExchange;
            context.spaceBackgroundTemperatureKelvin = spaceBackgroundTemperatureKelvin;
            context.minimumSurfaceEnthalpy = minimumSurfaceEnthalpy;
            context.maximumSurfaceEnthalpy = maximumSurfaceEnthalpy;
            context.lowerLayerMassKilogramsPerSquareMeter = lowerLayerMass;
            context.upperLayerMassKilogramsPerSquareMeter = upperLayerMass;
            context.lowerLayerMomentum = atmosphereState.lowerLayerMomentumAndTemperature.xyz;
            context.exnerPressureRatio = exnerPressureRatio;

            totalCreditedSolarJoules += advanceTwoLayerAtmosphereCoupledSubstepGpu(
                context, substepSeconds, surfaceEnthalpyHigh, surfaceEnthalpyLow,
                lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, upperLayerEnthalpyHigh, upperLayerEnthalpyLow,
                cumulativeRadiatedHigh, cumulativeRadiatedLow, cumulativeAbsorbedSolarHigh, cumulativeAbsorbedSolarLow
            );
            remainingSeconds = max(0.0, remainingSeconds - substepSeconds);
        }
        meanTopOfAtmosphereAbsorbedShortwaveFluxOut = totalCreditedSolarJoules / deltaSeconds;
    }

    atmosphereState.layerEnthalpyDoubleSingle = float4(
        lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, upperLayerEnthalpyHigh, upperLayerEnthalpyLow
    );
    atmosphereState.cumulativeTopOfAtmosphereRadiativeLedger = float4(
        cumulativeRadiatedHigh, cumulativeRadiatedLow, cumulativeAbsorbedSolarHigh, cumulativeAbsorbedSolarLow
    );
    atmosphereState.lowerLayerMomentumAndTemperature.w =
        (lowerLayerHeatCapacity > 0.0) ? max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0) : 0.0;
    atmosphereState.upperLayerMomentumAndTemperature.w =
        (upperLayerHeatCapacity > 0.0) ? max((upperLayerEnthalpyHigh + upperLayerEnthalpyLow) / upperLayerHeatCapacity, 0.0) : 0.0;
}
