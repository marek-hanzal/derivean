#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereSurfacePhaseBridge.slang"
#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/DryConvectiveAdjustment.slang"
#include "simulation/atmosphere/PlanetAtmosphereCellState.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereLinearSolver.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereStepSizing.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereSubstepNewton.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"

// Advances one SCVT column across deltaSeconds with exact piecewise-phase closed-form transfer when
// radiation is disabled, or adaptive reject-and-bisect implicit 3x3 radiative-convective balance otherwise.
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
                applyClosedFormSensibleHeatExchangeGpu(
                    thermodynamicMaterial, surfaceFluidDepthMeters, minimumSurfaceEnthalpy, maximumSurfaceEnthalpy,
                    lowerLayerMass, upperLayerMass, atmosphereState.lowerLayerMomentumAndTemperature.xyz,
                    specificHeatCapacity, specificGasConstant, surfaceGravity, sensibleHeatTransferCoefficient,
                    minimumSurfaceWindSpeed, configuredMinimumTemperature, minimumLowerEnthalpy, maximumLowerEnthalpy,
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
        const uint maximumAdaptiveAttempts = max(clampedMaximumSubsteps * 6u, 48u);
        const float surfaceVolumetricHeatCapacity =
            thermodynamicMaterial.densityAndThermodynamics.x * thermodynamicMaterial.heatCapacityAndConductivity.x;
        const bool hasFluidColumn = (surfaceFluidDepthMeters > 0.0) && (surfaceVolumetricHeatCapacity > 0.0);

        float elapsedSecondsHigh = 0.0;
        float elapsedSecondsLow = 0.0;
        float remainingSeconds = deltaSeconds;
        float trialSubstepSeconds = 0.0;
        float totalCreditedSolarJoules = 0.0;

        for (uint attemptIndex = 0u; attemptIndex < maximumAdaptiveAttempts && remainingSeconds > 0.0; ++attemptIndex) {
            const float currentSurfaceSpecificEnthalpy = hasFluidColumn ? ((surfaceEnthalpyHigh + surfaceEnthalpyLow) / surfaceFluidDepthMeters) : 0.0;
            float surfaceAlbedo = 1.0;
            float surfaceThermalEmissivity = 0.0;
            resolveAtmosphereSurfaceOpticalPropertiesGpu(
                currentSurfaceSpecificEnthalpy, thermodynamicMaterial, opticalMaterialWithoutPhaseTransition,
                liquidSurfaceAlbedo, solidSurfaceAlbedo, liquidThermalEmissivity, solidThermalEmissivity,
                hasFluidColumn, surfaceAlbedo, surfaceThermalEmissivity
            );

            if (trialSubstepSeconds <= 0.0) {
                float currentSurfaceTemperature = 0.0;
                float ignoredSurfaceSlope = 1.0;
                if (hasFluidColumn) {
                    evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
                        currentSurfaceSpecificEnthalpy, thermodynamicMaterial, currentSurfaceTemperature, ignoredSurfaceSlope
                    );
                }
                const float currentLowerTemperature = (lowerLayerHeatCapacity > 0.0) ? max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0) : 0.0;
                const float currentUpperTemperature = (upperLayerHeatCapacity > 0.0) ? max((upperLayerEnthalpyHigh + upperLayerEnthalpyLow) / upperLayerHeatCapacity, 0.0) : 0.0;
                trialSubstepSeconds = estimateInitialRadiativeSubstepSecondsGpu(
                    opticalProperties, surfaceAlbedo, surfaceThermalEmissivity, clampedIncidentSolar, applyLongwaveExchange,
                    spaceBackgroundTemperatureKelvin, currentSurfaceTemperature, currentLowerTemperature, currentUpperTemperature,
                    hasFluidColumn ? (surfaceVolumetricHeatCapacity * surfaceFluidDepthMeters) : 0.0,
                    lowerLayerHeatCapacity, upperLayerHeatCapacity, hasFluidColumn, remainingSeconds, clampedMaximumSubsteps
                );
            }

            const float substepSeconds = min(remainingSeconds, trialSubstepSeconds);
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

            float creditedSolarJoules = 0.0;
            const bool substepConverged = tryAdvanceTwoLayerAtmosphereCoupledSubstepGpu(
                context, substepSeconds, surfaceEnthalpyHigh, surfaceEnthalpyLow,
                lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, upperLayerEnthalpyHigh, upperLayerEnthalpyLow,
                cumulativeRadiatedHigh, cumulativeRadiatedLow, cumulativeAbsorbedSolarHigh, cumulativeAbsorbedSolarLow,
                creditedSolarJoules
            );
            if (substepConverged) {
                totalCreditedSolarJoules += creditedSolarJoules;
                addDoubleSingleFastMathSafe(elapsedSecondsHigh, elapsedSecondsLow, substepSeconds);
                remainingSeconds = max(0.0, (deltaSeconds - elapsedSecondsHigh) - elapsedSecondsLow);
                trialSubstepSeconds = min(remainingSeconds, substepSeconds * 2.0);
            } else {
                trialSubstepSeconds = 0.5 * substepSeconds;
                if (trialSubstepSeconds <= 1.0e-7 * deltaSeconds) {
                    break;
                }
            }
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
