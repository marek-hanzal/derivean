#pragma once

#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"
#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/DryConvectiveAdjustment.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereLinearSolver.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"

struct TwoLayerSubstepContextGpu {
    PlanetAtmosphereUniforms atmosphereUniforms;
    TwoLayerOpticalPropertiesGpu opticalProperties;
    GpuMaterialParameters thermodynamicMaterial;
    float surfaceFluidDepthMeters;
    float surfaceAlbedo;
    float surfaceThermalEmissivity;
    float incidentSolarFluxWattsPerSquareMeter;
    bool applyLongwaveExchange;
    float spaceBackgroundTemperatureKelvin;
    float minimumSurfaceEnthalpy;
    float maximumSurfaceEnthalpy;
    float lowerLayerMassKilogramsPerSquareMeter;
    float upperLayerMassKilogramsPerSquareMeter;
    float3 lowerLayerMomentum;
    float exnerPressureRatio;
};

// Advances one coupled 3-reservoir (surface, lower layer, upper layer) substep using an unconditionally
// stable increment-form Backward Euler damped Newton solver, booking exact 48-bit energy closure.
float advanceTwoLayerAtmosphereCoupledSubstepGpu(
    TwoLayerSubstepContextGpu context,
    float substepDeltaSeconds,
    inout float surfaceEnthalpyHigh, inout float surfaceEnthalpyLow,
    inout float lowerLayerEnthalpyHigh, inout float lowerLayerEnthalpyLow,
    inout float upperLayerEnthalpyHigh, inout float upperLayerEnthalpyLow,
    inout float cumulativeTopOfAtmosphereRadiatedHigh, inout float cumulativeTopOfAtmosphereRadiatedLow,
    inout float cumulativeTopOfAtmosphereAbsorbedSolarHigh, inout float cumulativeTopOfAtmosphereAbsorbedSolarLow
) {
    const float specificHeatCapacity = max(context.atmosphereUniforms.atmosphereFlagsAndThermodynamics.y, 0.0);
    const float specificGasConstant = max(context.atmosphereUniforms.atmosphereFlagsAndThermodynamics.z, 0.0);
    const float sensibleHeatTransferCoefficient = max(context.atmosphereUniforms.atmosphereOpticalParameters.z, 0.0);
    const float minimumSurfaceWindSpeed = max(context.atmosphereUniforms.atmosphereOpticalParameters.w, 0.0);
    const bool enableDryConvectiveAdjustment = (context.atmosphereUniforms.atmosphereConvectionAndBounds.x > 0.5);
    const float convectiveAdjustmentTimescaleSeconds = context.atmosphereUniforms.atmosphereConvectionAndBounds.y;
    const float configuredMinimumTemperature = max(context.atmosphereUniforms.atmosphereConvectionAndBounds.z, 0.0);
    const float effectiveMinimumTemperature = min(configuredMinimumTemperature, max(context.spaceBackgroundTemperatureKelvin, 0.0));
    const float maximumAtmosphereTemperature = max(context.atmosphereUniforms.atmosphereConvectionAndBounds.w, effectiveMinimumTemperature);
    const float surfaceGravity = max(context.atmosphereUniforms.atmosphereGravityAndReserved.x, 0.0);

    const float surfaceDensity = context.thermodynamicMaterial.densityAndThermodynamics.x;
    const float surfaceSpecificHeat = context.thermodynamicMaterial.heatCapacityAndConductivity.x;
    const float surfaceInverseVolumetricHeatCapacity = context.thermodynamicMaterial.heatCapacityAndConductivity.y;
    const float surfaceVolumetricHeatCapacity = surfaceDensity * surfaceSpecificHeat;
    const bool surfaceActive =
        (context.surfaceFluidDepthMeters > 0.0) && (surfaceVolumetricHeatCapacity > 0.0) && (surfaceInverseVolumetricHeatCapacity > 0.0);
    const float lowerLayerHeatCapacity = context.lowerLayerMassKilogramsPerSquareMeter * specificHeatCapacity;
    const float upperLayerHeatCapacity = context.upperLayerMassKilogramsPerSquareMeter * specificHeatCapacity;
    const bool lowerActive = lowerLayerHeatCapacity > 0.0;
    const bool upperActive = upperLayerHeatCapacity > 0.0;

    const float startSurfaceSpecificEnthalpy = surfaceActive ? ((surfaceEnthalpyHigh + surfaceEnthalpyLow) / context.surfaceFluidDepthMeters) : 0.0;
    float startSurfaceTemperature = 0.0;
    float startSurfaceTemperatureSlope = 0.0;
    if (surfaceActive) {
        evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
            startSurfaceSpecificEnthalpy, context.thermodynamicMaterial, startSurfaceTemperature, startSurfaceTemperatureSlope
        );
    }
    const float startLowerTemperature = lowerActive ? max((lowerLayerEnthalpyHigh + lowerLayerEnthalpyLow) / lowerLayerHeatCapacity, 0.0) : 0.0;
    const float startUpperTemperature = upperActive ? max((upperLayerEnthalpyHigh + upperLayerEnthalpyLow) / upperLayerHeatCapacity, 0.0) : 0.0;

    const TwoLayerShortwaveAbsorptionGpu shortwaveAbsorption = evaluateTwoLayerShortwaveAbsorptionGpu(
        context.opticalProperties, context.surfaceAlbedo, context.incidentSolarFluxWattsPerSquareMeter
    );
    const float3 shortwaveFluxes = float3(
        surfaceActive ? shortwaveAbsorption.surfaceAbsorbedShortwaveWattsPerSquareMeter : 0.0,
        lowerActive ? shortwaveAbsorption.lowerLayerAbsorbedShortwaveWattsPerSquareMeter : 0.0,
        upperActive ? shortwaveAbsorption.upperLayerAbsorbedShortwaveWattsPerSquareMeter : 0.0
    );
    const float sensibleHeatConductance = (surfaceActive && lowerActive)
        ? computeBulkSensibleHeatConductanceGpu(
              context.lowerLayerMassKilogramsPerSquareMeter, context.upperLayerMassKilogramsPerSquareMeter,
              context.lowerLayerMomentum, startLowerTemperature, specificHeatCapacity, specificGasConstant,
              surfaceGravity, sensibleHeatTransferCoefficient, minimumSurfaceWindSpeed, configuredMinimumTemperature
          )
        : 0.0;

    float3 longwaveJacobianSurfaceRow = float3(0.0, 0.0, 0.0);
    float3 longwaveJacobianLowerRow = float3(0.0, 0.0, 0.0);
    float3 longwaveJacobianUpperRow = float3(0.0, 0.0, 0.0);
    const float activeSurfaceEmissivity = (context.applyLongwaveExchange && surfaceActive) ? context.surfaceThermalEmissivity : 0.0;
    if (context.applyLongwaveExchange) {
        computeTwoLayerLongwaveNegativeBlackbodyJacobianGpu(
            context.opticalProperties, activeSurfaceEmissivity,
            longwaveJacobianSurfaceRow, longwaveJacobianLowerRow, longwaveJacobianUpperRow
        );
    }

    const float minimumLowerEnthalpy = lowerLayerHeatCapacity * effectiveMinimumTemperature;
    const float maximumLowerEnthalpy = lowerLayerHeatCapacity * maximumAtmosphereTemperature;
    const float minimumUpperEnthalpy = upperLayerHeatCapacity * effectiveMinimumTemperature;
    const float maximumUpperEnthalpy = upperLayerHeatCapacity * maximumAtmosphereTemperature;

    const float3 minimumDeltaEnthalpy = float3(
        surfaceActive ? (-max(0.0, (surfaceEnthalpyHigh - context.minimumSurfaceEnthalpy) + surfaceEnthalpyLow) * surfaceVolumetricHeatCapacity) : 0.0,
        lowerActive ? -max(0.0, (lowerLayerEnthalpyHigh - minimumLowerEnthalpy) + lowerLayerEnthalpyLow) : 0.0,
        upperActive ? -max(0.0, (upperLayerEnthalpyHigh - minimumUpperEnthalpy) + upperLayerEnthalpyLow) : 0.0
    );
    const float3 maximumDeltaEnthalpy = float3(
        surfaceActive ? (max(0.0, (context.maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow) * surfaceVolumetricHeatCapacity) : 0.0,
        lowerActive ? max(0.0, (maximumLowerEnthalpy - lowerLayerEnthalpyHigh) - lowerLayerEnthalpyLow) : 0.0,
        upperActive ? max(0.0, (maximumUpperEnthalpy - upperLayerEnthalpyHigh) - upperLayerEnthalpyLow) : 0.0
    );

    const float surfaceMinimumSpecificEnthalpy = surfaceActive ? (context.minimumSurfaceEnthalpy / context.surfaceFluidDepthMeters) : 0.0;
    const float surfaceMaximumSpecificEnthalpy = surfaceActive ? (context.maximumSurfaceEnthalpy / context.surfaceFluidDepthMeters) : 0.0;
    const float inverseSurfaceColumnHeatCapacity = surfaceActive ? (surfaceInverseVolumetricHeatCapacity / context.surfaceFluidDepthMeters) : 0.0;

    float3 deltaEnthalpy = float3(0.0, 0.0, 0.0);
    for (uint iterationIndex = 0u; iterationIndex < 10u; ++iterationIndex) {
        float deltaSurfaceTemperature = 0.0;
        float candidateSurfaceTemperature = startSurfaceTemperature;
        float surfaceTemperatureSlopeWithRespectToEnergy = 0.0;
        if (surfaceActive) {
            const float deltaSurfaceSpecificEnthalpy = deltaEnthalpy.x * inverseSurfaceColumnHeatCapacity;
            if (abs(deltaSurfaceSpecificEnthalpy) < 1.0e-4 * max(startSurfaceSpecificEnthalpy, 1.0)) {
                deltaSurfaceTemperature = deltaSurfaceSpecificEnthalpy * startSurfaceTemperatureSlope;
                candidateSurfaceTemperature = max(startSurfaceTemperature + deltaSurfaceTemperature, 0.0);
                surfaceTemperatureSlopeWithRespectToEnergy = startSurfaceTemperatureSlope * inverseSurfaceColumnHeatCapacity;
            } else {
                float candidateSlope = 0.0;
                evaluateSurfaceTemperatureAndSlopeFromSpecificEnthalpyGpu(
                    clamp(startSurfaceSpecificEnthalpy + deltaSurfaceSpecificEnthalpy, surfaceMinimumSpecificEnthalpy, surfaceMaximumSpecificEnthalpy),
                    context.thermodynamicMaterial, candidateSurfaceTemperature, candidateSlope
                );
                deltaSurfaceTemperature = candidateSurfaceTemperature - startSurfaceTemperature;
                surfaceTemperatureSlopeWithRespectToEnergy = candidateSlope * inverseSurfaceColumnHeatCapacity;
            }
        }

        const float deltaLowerTemperature = lowerActive ? (deltaEnthalpy.y / lowerLayerHeatCapacity) : 0.0;
        const float deltaUpperTemperature = upperActive ? (deltaEnthalpy.z / upperLayerHeatCapacity) : 0.0;
        const float candidateLowerTemperature = lowerActive ? max(startLowerTemperature + deltaLowerTemperature, 0.0) : 0.0;
        const float candidateUpperTemperature = upperActive ? max(startUpperTemperature + deltaUpperTemperature, 0.0) : 0.0;

        float3 longwaveHeating = float3(0.0, 0.0, 0.0);
        if (context.applyLongwaveExchange) {
            const TwoLayerLongwaveFluxesGpu longwaveFluxes = evaluateTwoLayerLongwaveFluxesFromAnomaliesGpu(
                context.opticalProperties, activeSurfaceEmissivity,
                surfaceActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startSurfaceTemperature, deltaSurfaceTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0,
                lowerActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startLowerTemperature, deltaLowerTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0,
                upperActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startUpperTemperature, deltaUpperTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0
            );
            longwaveHeating = float3(
                surfaceActive ? longwaveFluxes.surfaceNetLongwaveHeatingWattsPerSquareMeter : 0.0,
                lowerActive ? longwaveFluxes.lowerLayerNetLongwaveHeatingWattsPerSquareMeter : 0.0,
                upperActive ? longwaveFluxes.upperLayerNetLongwaveHeatingWattsPerSquareMeter : 0.0
            );
        }

        const float sensibleHeatFlux = sensibleHeatConductance * ((startSurfaceTemperature - startLowerTemperature) + (deltaSurfaceTemperature - deltaLowerTemperature));
        const float convectiveExcessKelvin = (context.exnerPressureRatio * startLowerTemperature - startUpperTemperature) + (context.exnerPressureRatio * deltaLowerTemperature - deltaUpperTemperature);
        float convectiveConductance = 0.0;
        float convectiveFlux = 0.0;
        if (enableDryConvectiveAdjustment && lowerActive && upperActive && convectiveExcessKelvin > 0.0) {
            const float peakAtmosphereTemperature = max(candidateLowerTemperature, candidateUpperTemperature);
            const float radiativeConductanceScale = context.applyLongwaveExchange
                ? (4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * peakAtmosphereTemperature * peakAtmosphereTemperature * peakAtmosphereTemperature)
                : 0.0;
            convectiveConductance = computeDryConvectiveConductanceGpu(
                context.lowerLayerMassKilogramsPerSquareMeter, context.upperLayerMassKilogramsPerSquareMeter, specificHeatCapacity,
                context.exnerPressureRatio, convectiveAdjustmentTimescaleSeconds, max(radiativeConductanceScale, sensibleHeatConductance), substepDeltaSeconds
            );
            convectiveFlux = convectiveConductance * convectiveExcessKelvin;
        }

        const float3 netFluxes = float3(
            surfaceActive ? (shortwaveFluxes.x + longwaveHeating.x - sensibleHeatFlux) : 0.0,
            lowerActive ? (shortwaveFluxes.y + longwaveHeating.y + sensibleHeatFlux - convectiveFlux) : 0.0,
            upperActive ? (shortwaveFluxes.z + longwaveHeating.z + convectiveFlux) : 0.0
        );
        const float3 residual = deltaEnthalpy - substepDeltaSeconds * netFluxes;
        const float3 residualScale = max(abs(deltaEnthalpy), max(substepDeltaSeconds * abs(netFluxes), float3(1.0, 1.0, 1.0)));
        const float relativeResidual = max(abs(residual.x) / residualScale.x, max(abs(residual.y) / residualScale.y, abs(residual.z) / residualScale.z));
        if ((iterationIndex > 0u && relativeResidual < 1.0e-6) || (abs(residual.x) == 0.0 && abs(residual.y) == 0.0 && abs(residual.z) == 0.0)) {
            break;
        }

        const float3 radiationSlopes = context.applyLongwaveExchange
            ? (4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * float3(
                  surfaceActive ? (candidateSurfaceTemperature * candidateSurfaceTemperature * candidateSurfaceTemperature) : 0.0,
                  lowerActive ? (candidateLowerTemperature * candidateLowerTemperature * candidateLowerTemperature) : 0.0,
                  upperActive ? (candidateUpperTemperature * candidateUpperTemperature * candidateUpperTemperature) : 0.0
              ))
            : float3(0.0, 0.0, 0.0);
        const float3 temperatureSlopesWithRespectToEnergy = float3(
            surfaceTemperatureSlopeWithRespectToEnergy,
            lowerActive ? (1.0 / lowerLayerHeatCapacity) : 0.0,
            upperActive ? (1.0 / upperLayerHeatCapacity) : 0.0
        );

        const float3 fluxDerivativeSurfaceRow = longwaveJacobianSurfaceRow * radiationSlopes + float3(sensibleHeatConductance, -sensibleHeatConductance, 0.0);
        const float3 fluxDerivativeLowerRow = longwaveJacobianLowerRow * radiationSlopes + float3(-sensibleHeatConductance, sensibleHeatConductance + convectiveConductance * context.exnerPressureRatio, -convectiveConductance);
        const float3 fluxDerivativeUpperRow = longwaveJacobianUpperRow * radiationSlopes + float3(0.0, -convectiveConductance * context.exnerPressureRatio, convectiveConductance);

        const float3 jacobianRow0 = surfaceActive ? (float3(1.0, 0.0, 0.0) + substepDeltaSeconds * (fluxDerivativeSurfaceRow * temperatureSlopesWithRespectToEnergy)) : float3(1.0, 0.0, 0.0);
        const float3 jacobianRow1 = lowerActive ? (float3(0.0, 1.0, 0.0) + substepDeltaSeconds * (fluxDerivativeLowerRow * temperatureSlopesWithRespectToEnergy)) : float3(0.0, 1.0, 0.0);
        const float3 jacobianRow2 = upperActive ? (float3(0.0, 0.0, 1.0) + substepDeltaSeconds * (fluxDerivativeUpperRow * temperatureSlopesWithRespectToEnergy)) : float3(0.0, 0.0, 1.0);

        const float3 newtonStep = solveLinearSystem3x3Gpu(jacobianRow0, jacobianRow1, jacobianRow2, -residual);
        const float dampingFactor = computeNewtonTemperatureDampingFactorGpu(
            newtonStep,
            temperatureSlopesWithRespectToEnergy,
            float3(candidateSurfaceTemperature, candidateLowerTemperature, candidateUpperTemperature)
        );
        deltaEnthalpy = clamp(deltaEnthalpy + dampingFactor * newtonStep, minimumDeltaEnthalpy, maximumDeltaEnthalpy);
    }

    const float appliedSurfaceDepthDeltaTheta = surfaceActive
        ? clamp(
              deltaEnthalpy.x * surfaceInverseVolumetricHeatCapacity,
              -max(0.0, (surfaceEnthalpyHigh - context.minimumSurfaceEnthalpy) + surfaceEnthalpyLow),
              max(0.0, (context.maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow)
          )
        : 0.0;
    const float appliedLowerDeltaEnthalpy = lowerActive ? clamp(deltaEnthalpy.y, minimumDeltaEnthalpy.y, maximumDeltaEnthalpy.y) : 0.0;
    const float appliedUpperDeltaEnthalpy = upperActive ? clamp(deltaEnthalpy.z, minimumDeltaEnthalpy.z, maximumDeltaEnthalpy.z) : 0.0;

    const float creditedAbsorbedSolarJoules = applyAtmosphereRadiativeStepClosureGpu(
        surfaceEnthalpyHigh, surfaceEnthalpyLow, lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow,
        upperLayerEnthalpyHigh, upperLayerEnthalpyLow, cumulativeTopOfAtmosphereRadiatedHigh,
        cumulativeTopOfAtmosphereRadiatedLow, cumulativeTopOfAtmosphereAbsorbedSolarHigh,
        cumulativeTopOfAtmosphereAbsorbedSolarLow, surfaceDensity, surfaceSpecificHeat,
        appliedSurfaceDepthDeltaTheta, appliedLowerDeltaEnthalpy, appliedUpperDeltaEnthalpy,
        (shortwaveFluxes.x + shortwaveFluxes.y + shortwaveFluxes.z) * substepDeltaSeconds, context.applyLongwaveExchange
    );

    if (enableDryConvectiveAdjustment && convectiveAdjustmentTimescaleSeconds <= 0.0 && lowerActive && upperActive) {
        applyClosedFormDryConvectiveAdjustmentGpu(
            context.lowerLayerMassKilogramsPerSquareMeter, context.upperLayerMassKilogramsPerSquareMeter,
            specificHeatCapacity, context.exnerPressureRatio, 0.0, minimumLowerEnthalpy, maximumUpperEnthalpy,
            substepDeltaSeconds, lowerLayerEnthalpyHigh, lowerLayerEnthalpyLow, upperLayerEnthalpyHigh, upperLayerEnthalpyLow
        );
    }
    return creditedAbsorbedSolarJoules;
}
