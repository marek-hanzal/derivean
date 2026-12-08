#pragma once

#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"
#include "simulation/atmosphere/AtmosphereSurfacePhaseBridge.slang"
#include "simulation/atmosphere/BulkSensibleHeatExchange.slang"
#include "simulation/atmosphere/DryConvectiveAdjustment.slang"
#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereLinearSolver.slang"
#include "simulation/atmosphere/TwoLayerAtmosphereStepSizing.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"

// Attempts one coupled 3-reservoir (surface, lower layer, upper layer) implicit Backward Euler Newton
// substep with explicit residual and increment convergence verification. Returns true and commits exact
// 48-bit energy closure only on verified convergence; returns false leaving all state untouched otherwise.
bool tryAdvanceTwoLayerAtmosphereCoupledSubstepGpu(
    TwoLayerSubstepContextGpu context,
    float substepDeltaSeconds,
    inout float surfaceEnthalpyHigh, inout float surfaceEnthalpyLow,
    inout float lowerLayerEnthalpyHigh, inout float lowerLayerEnthalpyLow,
    inout float upperLayerEnthalpyHigh, inout float upperLayerEnthalpyLow,
    inout float cumulativeTopOfAtmosphereRadiatedHigh, inout float cumulativeTopOfAtmosphereRadiatedLow,
    inout float cumulativeTopOfAtmosphereAbsorbedSolarHigh, inout float cumulativeTopOfAtmosphereAbsorbedSolarLow,
    out float creditedAbsorbedSolarJoulesOut
) {
    creditedAbsorbedSolarJoulesOut = 0.0;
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

    const SurfacePhaseSegmentsGpu surfacePhaseSegments = computeSurfacePhaseSegmentsGpu(context.thermodynamicMaterial);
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

    static const uint kMaximumNewtonIterations = 24u;
    float3 deltaEnthalpy = float3(0.0, 0.0, 0.0);
    bool converged = false;
    bool previousStepWasDamped = false;
    float previousStepRelativeTemperature = 1.0;
    float previousStepRelativeEnthalpy = 1.0;

    for (uint iterationIndex = 0u; iterationIndex <= kMaximumNewtonIterations; ++iterationIndex) {
        float candidateSurfaceSpecificEnthalpy = startSurfaceSpecificEnthalpy;
        float candidateSurfaceTemperature = startSurfaceTemperature;
        float deltaSurfaceTemperature = 0.0;
        float surfaceTemperatureSlopeWithRespectToEnergy = 0.0;
        if (surfaceActive) {
            evaluateSurfaceTemperatureIncrementFromDeltaEnthalpyGpu(
                surfacePhaseSegments, context.thermodynamicMaterial, startSurfaceSpecificEnthalpy,
                startSurfaceTemperature, startSurfaceTemperatureSlope, surfaceMinimumSpecificEnthalpy,
                surfaceMaximumSpecificEnthalpy, inverseSurfaceColumnHeatCapacity, deltaEnthalpy.x,
                candidateSurfaceSpecificEnthalpy, candidateSurfaceTemperature,
                deltaSurfaceTemperature, surfaceTemperatureSlopeWithRespectToEnergy
            );
        }

        const float deltaLowerTemperature = lowerActive ? (deltaEnthalpy.y / lowerLayerHeatCapacity) : 0.0;
        const float deltaUpperTemperature = upperActive ? (deltaEnthalpy.z / upperLayerHeatCapacity) : 0.0;
        const float candidateLowerTemperature = lowerActive ? max(startLowerTemperature + deltaLowerTemperature, 0.0) : 0.0;
        const float candidateUpperTemperature = upperActive ? max(startUpperTemperature + deltaUpperTemperature, 0.0) : 0.0;

        float3 longwaveHeating = float3(0.0, 0.0, 0.0);
        float maximumLongwaveAnomaly = 0.0;
        if (context.applyLongwaveExchange) {
            const float surfaceAnomaly = surfaceActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startSurfaceTemperature, deltaSurfaceTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0;
            const float lowerAnomaly = lowerActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startLowerTemperature, deltaLowerTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0;
            const float upperAnomaly = upperActive ? computeStefanBoltzmannFluxAnomalyWithDeltaGpu(startUpperTemperature, deltaUpperTemperature, context.spaceBackgroundTemperatureKelvin) : 0.0;
            maximumLongwaveAnomaly = max(abs(surfaceAnomaly), max(abs(lowerAnomaly), abs(upperAnomaly)));
            const TwoLayerLongwaveFluxesGpu longwaveFluxes = evaluateTwoLayerLongwaveFluxesFromAnomaliesGpu(
                context.opticalProperties, activeSurfaceEmissivity, surfaceAnomaly, lowerAnomaly, upperAnomaly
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
                ? (4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * peakAtmosphereTemperature * peakAtmosphereTemperature * peakAtmosphereTemperature) : 0.0;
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
        const float3 rawResidual = deltaEnthalpy - substepDeltaSeconds * netFluxes;
        bool surfaceClamped = false;
        bool lowerClamped = false;
        bool upperClamped = false;
        float3 projectedResidual = float3(0.0, 0.0, 0.0);
        float3 energyScale = float3(1.0, 1.0, 1.0);
        projectBackwardEulerResidualAndScaleGpu(
            surfaceActive, lowerActive, upperActive, deltaEnthalpy, minimumDeltaEnthalpy, maximumDeltaEnthalpy,
            rawResidual, shortwaveFluxes, activeSurfaceEmissivity, context.opticalProperties, maximumLongwaveAnomaly,
            sensibleHeatFlux, convectiveFlux, substepDeltaSeconds,
            surfaceClamped, lowerClamped, upperClamped, projectedResidual, energyScale
        );
        if (isTwoLayerBackwardEulerIterateConvergedGpu(
                iterationIndex, previousStepWasDamped, projectedResidual, energyScale,
                previousStepRelativeTemperature, previousStepRelativeEnthalpy, (convectiveFlux > 0.0 || sensibleHeatConductance > 0.0))) {
            converged = true;
            break;
        }
        if (iterationIndex == kMaximumNewtonIterations) {
            break;
        }

        const float3 candidateTemperatures = float3(candidateSurfaceTemperature, candidateLowerTemperature, candidateUpperTemperature);
        const float3 temperatureSlopesWithRespectToEnergy = float3(
            surfaceTemperatureSlopeWithRespectToEnergy, lowerActive ? (1.0 / lowerLayerHeatCapacity) : 0.0, upperActive ? (1.0 / upperLayerHeatCapacity) : 0.0
        );
        float3 newtonStep = float3(0.0, 0.0, 0.0);
        if (!solveTwoLayerBackwardEulerNewtonStepGpu(
                surfaceActive, lowerActive, upperActive, surfaceClamped, lowerClamped, upperClamped,
                context.applyLongwaveExchange, candidateTemperatures, temperatureSlopesWithRespectToEnergy,
                longwaveJacobianSurfaceRow, longwaveJacobianLowerRow, longwaveJacobianUpperRow,
                sensibleHeatConductance, convectiveConductance, context.exnerPressureRatio,
                substepDeltaSeconds, projectedResidual, newtonStep)) {
            break;
        }
        const float3 effectiveDampingSlopes = float3(
            surfaceActive ? max(surfaceTemperatureSlopeWithRespectToEnergy, inverseSurfaceColumnHeatCapacity) : 0.0,
            lowerActive ? (1.0 / lowerLayerHeatCapacity) : 0.0, upperActive ? (1.0 / upperLayerHeatCapacity) : 0.0
        );
        const float dampingFactor = computeNewtonTemperatureDampingFactorGpu(
            newtonStep, effectiveDampingSlopes, candidateTemperatures,
            surfaceActive, surfacePhaseSegments, candidateSurfaceSpecificEnthalpy, inverseSurfaceColumnHeatCapacity
        );
        previousStepWasDamped = (dampingFactor < 0.999);
        const float3 appliedStep = dampingFactor * newtonStep;
        computeRelativeNewtonStepIncrementsGpu(
            surfaceActive, lowerActive, upperActive, appliedStep, temperatureSlopesWithRespectToEnergy,
            candidateTemperatures, energyScale, previousStepRelativeTemperature, previousStepRelativeEnthalpy
        );
        deltaEnthalpy = clamp(deltaEnthalpy + appliedStep, minimumDeltaEnthalpy, maximumDeltaEnthalpy);
    }

    if (!converged) {
        return false;
    }

    const float appliedSurfaceDepthDeltaTheta = surfaceActive
        ? clamp(deltaEnthalpy.x * surfaceInverseVolumetricHeatCapacity, -max(0.0, (surfaceEnthalpyHigh - context.minimumSurfaceEnthalpy) + surfaceEnthalpyLow), max(0.0, (context.maximumSurfaceEnthalpy - surfaceEnthalpyHigh) - surfaceEnthalpyLow))
        : 0.0;
    const float appliedLowerDeltaEnthalpy = lowerActive ? clamp(deltaEnthalpy.y, minimumDeltaEnthalpy.y, maximumDeltaEnthalpy.y) : 0.0;
    const float appliedUpperDeltaEnthalpy = upperActive ? clamp(deltaEnthalpy.z, minimumDeltaEnthalpy.z, maximumDeltaEnthalpy.z) : 0.0;

    creditedAbsorbedSolarJoulesOut = applyAtmosphereRadiativeStepClosureGpu(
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
    return true;
}
