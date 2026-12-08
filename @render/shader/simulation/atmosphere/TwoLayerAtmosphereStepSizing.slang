#pragma once

#include "simulation/atmosphere/PlanetAtmosphereUniforms.slang"
#include "simulation/atmosphere/TwoLayerGreyRadiation.slang"
#include "simulation/material/GpuMaterialParameters.slang"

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

// Estimates an initial coupled radiative substep duration incorporating both current layer temperatures
// and expected solar-forced grey radiative equilibrium temperature scale so cold sunlit starts bisect cleanly.
float estimateInitialRadiativeSubstepSecondsGpu(
    TwoLayerOpticalPropertiesGpu opticalProperties,
    float surfaceAlbedo,
    float surfaceThermalEmissivity,
    float incidentSolarFluxWattsPerSquareMeter,
    bool applyLongwaveExchange,
    float spaceBackgroundTemperatureKelvin,
    float currentSurfaceTemperatureKelvin,
    float currentLowerTemperatureKelvin,
    float currentUpperTemperatureKelvin,
    float surfaceColumnHeatCapacity,
    float lowerLayerHeatCapacity,
    float upperLayerHeatCapacity,
    bool hasFluidColumn,
    float remainingSeconds,
    uint nominalMaximumSubsteps
) {
    if (!applyLongwaveExchange || nominalMaximumSubsteps <= 1u) {
        return remainingSeconds;
    }

    float expectedRadiativeTemperature = max(spaceBackgroundTemperatureKelvin, 0.0);
    if (incidentSolarFluxWattsPerSquareMeter > 0.0) {
        const TwoLayerShortwaveAbsorptionGpu stepShortwave = evaluateTwoLayerShortwaveAbsorptionGpu(
            opticalProperties, surfaceAlbedo, incidentSolarFluxWattsPerSquareMeter
        );
        const float effectiveSurfaceEmissivity = max(surfaceThermalEmissivity, 0.1);
        const float greenhouseAmplification =
            (1.0 / effectiveSurfaceEmissivity) +
            (opticalProperties.lowerLayerLongwaveEmissivity /
             max(2.0 - opticalProperties.lowerLayerLongwaveEmissivity, 1.0)) +
            (opticalProperties.upperLayerLongwaveEmissivity /
             max(2.0 - opticalProperties.upperLayerLongwaveEmissivity, 1.0));
        expectedRadiativeTemperature = computeRadiativeEquilibriumTemperatureKelvinGpu(
            spaceBackgroundTemperatureKelvin,
            stepShortwave.topOfAtmosphereAbsorbedShortwaveWattsPerSquareMeter * greenhouseAmplification,
            1.0
        );
    }

    const float peakTemperature = max(
        expectedRadiativeTemperature,
        max(currentSurfaceTemperatureKelvin, max(currentLowerTemperatureKelvin, currentUpperTemperatureKelvin))
    );
    const float radiativeRateScale =
        4.0 * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth *
        peakTemperature * peakTemperature * peakTemperature;
    const float minimumCapacity = (lowerLayerHeatCapacity > 0.0 && upperLayerHeatCapacity > 0.0)
        ? min(lowerLayerHeatCapacity, upperLayerHeatCapacity)
        : max(lowerLayerHeatCapacity, upperLayerHeatCapacity);
    const float dimensionlessStiffness =
        (minimumCapacity > 0.0) ? ((radiativeRateScale * remainingSeconds) / minimumCapacity) : 0.0;
    if (dimensionlessStiffness <= 0.25) {
        return remainingSeconds;
    }

    float candidateStep = remainingSeconds / float(nominalMaximumSubsteps);
    if (hasFluidColumn && surfaceColumnHeatCapacity > 0.0 && radiativeRateScale > 0.0) {
        const float surfaceCoolingScale = (0.35 * surfaceColumnHeatCapacity) / radiativeRateScale;
        candidateStep = min(candidateStep, max(surfaceCoolingScale, remainingSeconds * 1.0e-5));
    }
    return min(remainingSeconds, candidateStep);
}

// Verifies Backward Euler convergence against both physical energy/flux residual and Newton step
// increments (temperature and enthalpy, covering isothermal phase plateaus where dT/dtheta == 0).
bool isTwoLayerBackwardEulerIterateConvergedGpu(
    uint iterationIndex,
    bool previousStepWasDamped,
    float3 projectedResidual,
    float3 energyScale,
    float previousStepRelativeTemperature,
    float previousStepRelativeEnthalpy,
    bool hasStiffInternalExchange
) {
    if (abs(projectedResidual.x) == 0.0 && abs(projectedResidual.y) == 0.0 && abs(projectedResidual.z) == 0.0) {
        return true;
    }
    if (iterationIndex == 0u || previousStepWasDamped) {
        return false;
    }
    const float relativeResidual = max(
        abs(projectedResidual.x) / energyScale.x,
        max(abs(projectedResidual.y) / energyScale.y, abs(projectedResidual.z) / energyScale.z)
    );
    if (relativeResidual < 2.0e-5 &&
        previousStepRelativeTemperature < 1.0e-4 &&
        previousStepRelativeEnthalpy < 1.0e-4) {
        return true;
    }
    const float columnResidualMagnitude = abs(projectedResidual.x + projectedResidual.y + projectedResidual.z);
    const float columnEnergyScale = energyScale.x + energyScale.y + energyScale.z;
    return (iterationIndex >= 2u) &&
           hasStiffInternalExchange &&
           (relativeResidual < 2.0e-3) &&
           (columnResidualMagnitude < 2.0e-5 * columnEnergyScale) &&
           (previousStepRelativeTemperature < 5.0e-6) &&
           (previousStepRelativeEnthalpy < 5.0e-6);
}

// Projects box-constrained Backward Euler residuals onto the active feasible set and computes
// physical gross-flux energy scales matching FP32 cancellation bounds.
void projectBackwardEulerResidualAndScaleGpu(
    bool surfaceActive,
    bool lowerActive,
    bool upperActive,
    float3 deltaEnthalpy,
    float3 minimumDeltaEnthalpy,
    float3 maximumDeltaEnthalpy,
    float3 rawResidual,
    float3 shortwaveFluxes,
    float activeSurfaceEmissivity,
    TwoLayerOpticalPropertiesGpu opticalProperties,
    float maximumLongwaveAnomaly,
    float sensibleHeatFlux,
    float convectiveFlux,
    float substepDeltaSeconds,
    out bool surfaceClampedOut,
    out bool lowerClampedOut,
    out bool upperClampedOut,
    out float3 projectedResidualOut,
    out float3 energyScaleOut
) {
    surfaceClampedOut = !surfaceActive ||
        (deltaEnthalpy.x <= minimumDeltaEnthalpy.x && rawResidual.x > 0.0) ||
        (deltaEnthalpy.x >= maximumDeltaEnthalpy.x && rawResidual.x < 0.0);
    lowerClampedOut = !lowerActive ||
        (deltaEnthalpy.y <= minimumDeltaEnthalpy.y && rawResidual.y > 0.0) ||
        (deltaEnthalpy.y >= maximumDeltaEnthalpy.y && rawResidual.y < 0.0);
    upperClampedOut = !upperActive ||
        (deltaEnthalpy.z <= minimumDeltaEnthalpy.z && rawResidual.z > 0.0) ||
        (deltaEnthalpy.z >= maximumDeltaEnthalpy.z && rawResidual.z < 0.0);
    projectedResidualOut = float3(
        surfaceClampedOut ? 0.0 : rawResidual.x,
        lowerClampedOut ? 0.0 : rawResidual.y,
        upperClampedOut ? 0.0 : rawResidual.z
    );
    const float3 physicalGrossFluxes = float3(
        surfaceActive ? (abs(shortwaveFluxes.x) + activeSurfaceEmissivity * maximumLongwaveAnomaly + abs(sensibleHeatFlux)) : 0.0,
        lowerActive ? (abs(shortwaveFluxes.y) + 2.0 * opticalProperties.lowerLayerLongwaveEmissivity * maximumLongwaveAnomaly + abs(sensibleHeatFlux) + abs(convectiveFlux)) : 0.0,
        upperActive ? (abs(shortwaveFluxes.z) + 2.0 * opticalProperties.upperLayerLongwaveEmissivity * maximumLongwaveAnomaly + abs(convectiveFlux)) : 0.0
    );
    energyScaleOut = max(abs(deltaEnthalpy), float3(1.0, 1.0, 1.0)) + substepDeltaSeconds * physicalGrossFluxes;
}

// Computes maximum relative temperature and enthalpy Newton step increments across active reservoirs.
void computeRelativeNewtonStepIncrementsGpu(
    bool surfaceActive,
    bool lowerActive,
    bool upperActive,
    float3 appliedStep,
    float3 temperatureSlopesWithRespectToEnergy,
    float3 candidateTemperatures,
    float3 energyScale,
    out float relativeTemperatureStepOut,
    out float relativeEnthalpyStepOut
) {
    const float3 stepTemperatureMagnitudes = abs(appliedStep * temperatureSlopesWithRespectToEnergy);
    const float3 temperatureReferenceScale = max(candidateTemperatures, float3(1.0, 1.0, 1.0));
    relativeTemperatureStepOut = max(
        surfaceActive ? (stepTemperatureMagnitudes.x / temperatureReferenceScale.x) : 0.0,
        max(
            lowerActive ? (stepTemperatureMagnitudes.y / temperatureReferenceScale.y) : 0.0,
            upperActive ? (stepTemperatureMagnitudes.z / temperatureReferenceScale.z) : 0.0
        )
    );
    relativeEnthalpyStepOut = max(
        surfaceActive ? (abs(appliedStep.x) / energyScale.x) : 0.0,
        max(
            lowerActive ? (abs(appliedStep.y) / energyScale.y) : 0.0,
            upperActive ? (abs(appliedStep.z) / energyScale.z) : 0.0
        )
    );
}
