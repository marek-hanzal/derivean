// The constant-forcing radiative integrator keeps all equilibrium limits, Newton brackets and residual energy updates on one numerical path. (304 lines)
#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/radiation/BackgroundRadiativeExchange.slang"
#include "simulation/radiation/RadiativeEquilibrium.slang"
#include "simulation/radiation/RadiativeTemperatureStep.slang"
#include "simulation/radiation/RadiativeTransitionTime.slang"

float computeSurfaceSolarAlbedoGpu(GpuMaterialParameters material) {
    return clamp(dot(material.opticalSurfaceAndEmission.xyz, float3(0.2126, 0.7152, 0.0722)), 0.0, 0.95);
}

// Unified 3-regime analytical Stefan-Boltzmann + constant radiative forcing (solar + background) enthalpy balance
// returning exact (netDeltaThetaOut, absorbedSolarThetaOut, radiatedThetaOut) for both solarFlux == 0 and solarFlux > 0,
// including T_background == 0 and near-equilibrium states with zero step-independent snap (#109, #118, #133).
// Accumulates regime enthalpy deltas directly without subtracting large FP32 enthalpies, preserving 60 Hz precision.
void computeNetRadiativeBalanceEnthalpyGpu(
    float initialSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    float thermalEmissivity,
    float thermalLayerDepthMeters,
    float absorbedSolarFluxWattsPerSquareMeter,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaEnthalpyOut,
    out float absorbedSolarEnthalpyOut,
    out float radiatedEnthalpyOut
) {
    netDeltaEnthalpyOut = 0.0;
    absorbedSolarEnthalpyOut = 0.0;
    radiatedEnthalpyOut = 0.0;
    const float inverseVolumetricHeatCapacity = thermodynamicMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || inverseVolumetricHeatCapacity <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return;
    }

    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float solarFluxWattsPerSquareMeter = max(0.0, absorbedSolarFluxWattsPerSquareMeter);
    const float absorbedSolarEnthalpy =
        (solarFluxWattsPerSquareMeter * inverseVolumetricHeatCapacity / thermalLayerDepthMeters) * deltaSeconds;
    if (thermalEmissivity <= 0.0) {
        // With only shortwave forcing, specific enthalpy grows linearly even across a phase plateau.
        netDeltaEnthalpyOut = absorbedSolarEnthalpy;
        absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
        return;
    }
    const float equilibriumTemperatureKelvin = computeRadiativeEquilibriumTemperatureKelvinGpu(
        clampedSpaceTemperatureKelvin,
        solarFluxWattsPerSquareMeter,
        thermalEmissivity
    );
    const float baseCoolingRate =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * inverseVolumetricHeatCapacity) /
        thermalLayerDepthMeters;
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    const float rawSolidHeatCapacityRatio = thermodynamicMaterial.phaseThermalAndOptical.x;
    const float solidHeatCapacityRatio =
        (latentTemperatureEquivalent > 0.0 && rawSolidHeatCapacityRatio > 0.0) ? rawSolidHeatCapacityRatio : 1.0;
    const float solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin =
        max(thermodynamicMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float enthalpySolidus = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float enthalpyLiquidus = liquidusTemperatureKelvin + liquidEnthalpyOffset;

    float currentEnthalpy = max(initialSpecificEnthalpyEquivalentKelvin, 0.0);
    float totalNetDeltaEnthalpy = 0.0;
    float startTemperatureKelvin = currentEnthalpy;
    if (latentTemperatureEquivalent > 0.0) {
        if (currentEnthalpy <= enthalpySolidus) {
            startTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
        } else if (currentEnthalpy >= enthalpyLiquidus) {
            startTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
        } else {
            startTemperatureKelvin =
                solidusTemperatureKelvin +
                ((currentEnthalpy - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                    meltingIntervalKelvin;
        }
    }

    // Zero-cancellation small-step 2nd-order Taylor path for live 60 Hz steps (3rd-order error <= 1.7e-7).
    const float initialOutgoingFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
        thermalEmissivity, startTemperatureKelvin, clampedSpaceTemperatureKelvin
    );
    const float initialNetEnthalpyRate =
        (solarFluxWattsPerSquareMeter - initialOutgoingFlux) * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
    const float linearDeltaEnthalpy = initialNetEnthalpyRate * deltaSeconds;
    const bool startsInMush =
        (latentTemperatureEquivalent > 0.0 && currentEnthalpy > enthalpySolidus && currentEnthalpy < enthalpyLiquidus);
    const bool startsInIsothermalPlateau = startsInMush && (meltingIntervalKelvin <= 1.0e-4);
    const float effectiveHeatCapacityScale0 = (latentTemperatureEquivalent <= 0.0)
        ? 1.0
        : ((currentEnthalpy <= enthalpySolidus)
               ? solidHeatCapacityRatio
               : ((startsInMush && meltingIntervalKelvin > 1.0e-4)
                      ? (mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin)
                      : 1.0));
    const float initialEffectiveCoolingRate = baseCoolingRate / effectiveHeatCapacityScale0;
    const float initialStiffness = startsInIsothermalPlateau
        ? 0.0
        : ((4.0 * initialEffectiveCoolingRate) *
           ((startTemperatureKelvin * startTemperatureKelvin) * startTemperatureKelvin) * deltaSeconds);
    const float stiffnessReferenceTemperatureKelvin = max(startTemperatureKelvin, equilibriumTemperatureKelvin);
    const float stiffnessBound = startsInIsothermalPlateau
        ? 0.0
        : ((4.0 * initialEffectiveCoolingRate) *
           ((stiffnessReferenceTemperatureKelvin * stiffnessReferenceTemperatureKelvin) *
            stiffnessReferenceTemperatureKelvin) *
           deltaSeconds);
    const bool staysInsideRegime = (latentTemperatureEquivalent <= 0.0) ||
        (currentEnthalpy > enthalpyLiquidus + abs(linearDeltaEnthalpy)) ||
        (currentEnthalpy < enthalpySolidus - abs(linearDeltaEnthalpy)) ||
        (startsInMush &&
         currentEnthalpy + linearDeltaEnthalpy > enthalpySolidus &&
         currentEnthalpy + linearDeltaEnthalpy < enthalpyLiquidus);
    if (abs(linearDeltaEnthalpy) <=
            1.0e-3 * stiffnessReferenceTemperatureKelvin * min(effectiveHeatCapacityScale0, 1.0) &&
        stiffnessBound < 1.0e-3 && staysInsideRegime) {
        netDeltaEnthalpyOut = totalNetDeltaEnthalpy + linearDeltaEnthalpy * (1.0 - 0.5 * initialStiffness);
        absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
        radiatedEnthalpyOut = absorbedSolarEnthalpy - netDeltaEnthalpyOut;
        return;
    }

    float remainingSeconds = deltaSeconds;
    bool hasFinalSinglePhaseStep = false;
    float finalRegimeTemperatureKelvin = startTemperatureKelvin;
    float finalRegimeCoolingRate = baseCoolingRate;
    float finalRegimeEnthalpyScale = 1.0;

    if (latentTemperatureEquivalent <= 0.0) {
        hasFinalSinglePhaseStep = true;
        finalRegimeTemperatureKelvin = currentEnthalpy;
        finalRegimeCoolingRate = baseCoolingRate;
        finalRegimeEnthalpyScale = 1.0;
    } else if (startTemperatureKelvin > equilibriumTemperatureKelvin) {
        if (currentEnthalpy > enthalpyLiquidus && remainingSeconds > 0.0) {
            const float liquidTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
            const float timeToLiquidus = computeTimeToReachRadiativeTemperatureGpu(
                liquidTemperatureKelvin, liquidusTemperatureKelvin, equilibriumTemperatureKelvin, baseCoolingRate
            );
            if (remainingSeconds >= timeToLiquidus) {
                totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                currentEnthalpy = enthalpyLiquidus;
                remainingSeconds -= timeToLiquidus;
            } else {
                hasFinalSinglePhaseStep = true;
                finalRegimeTemperatureKelvin = liquidTemperatureKelvin;
                finalRegimeCoolingRate = baseCoolingRate;
                finalRegimeEnthalpyScale = 1.0;
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy > enthalpySolidus && currentEnthalpy <= enthalpyLiquidus &&
            remainingSeconds > 0.0) {
            if (meltingIntervalKelvin <= 1.0e-4) {
                const float netOutgoingFlux =
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        thermalEmissivity, solidusTemperatureKelvin, clampedSpaceTemperatureKelvin
                    ) -
                    solarFluxWattsPerSquareMeter;
                if (netOutgoingFlux > 0.0) {
                    const float enthalpyRate =
                        netOutgoingFlux * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
                    const float timeToSolidus = (currentEnthalpy - enthalpySolidus) / enthalpyRate;
                    if (remainingSeconds >= timeToSolidus) {
                        totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                        currentEnthalpy = enthalpySolidus;
                        remainingSeconds -= timeToSolidus;
                    } else {
                        totalNetDeltaEnthalpy -= enthalpyRate * remainingSeconds;
                        remainingSeconds = 0.0;
                    }
                } else {
                    remainingSeconds = 0.0;
                }
            } else {
                const float effectiveHeatCapacityScale =
                    mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin;
                const float mushTemperatureKelvin =
                    solidusTemperatureKelvin +
                    ((currentEnthalpy - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) *
                        meltingIntervalKelvin;
                const float timeToSolidus = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperatureKelvin,
                    solidusTemperatureKelvin,
                    equilibriumTemperatureKelvin,
                    baseCoolingRate / effectiveHeatCapacityScale
                );
                if (remainingSeconds >= timeToSolidus) {
                    totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                    currentEnthalpy = enthalpySolidus;
                    remainingSeconds -= timeToSolidus;
                } else {
                    hasFinalSinglePhaseStep = true;
                    finalRegimeTemperatureKelvin = mushTemperatureKelvin;
                    finalRegimeCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
                    finalRegimeEnthalpyScale = effectiveHeatCapacityScale;
                }
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy <= enthalpySolidus && remainingSeconds > 0.0) {
            hasFinalSinglePhaseStep = true;
            finalRegimeTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
            finalRegimeCoolingRate = baseCoolingRate / solidHeatCapacityRatio;
            finalRegimeEnthalpyScale = solidHeatCapacityRatio;
        }
    } else if (startTemperatureKelvin < equilibriumTemperatureKelvin) {
        if (currentEnthalpy < enthalpySolidus && remainingSeconds > 0.0) {
            const float solidTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
            const float timeToSolidus = computeTimeToReachRadiativeTemperatureGpu(
                solidTemperatureKelvin,
                solidusTemperatureKelvin,
                equilibriumTemperatureKelvin,
                baseCoolingRate / solidHeatCapacityRatio
            );
            if (remainingSeconds >= timeToSolidus) {
                totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                currentEnthalpy = enthalpySolidus;
                remainingSeconds -= timeToSolidus;
            } else {
                hasFinalSinglePhaseStep = true;
                finalRegimeTemperatureKelvin = solidTemperatureKelvin;
                finalRegimeCoolingRate = baseCoolingRate / solidHeatCapacityRatio;
                finalRegimeEnthalpyScale = solidHeatCapacityRatio;
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy >= enthalpySolidus && currentEnthalpy < enthalpyLiquidus &&
            remainingSeconds > 0.0) {
            if (meltingIntervalKelvin <= 1.0e-4) {
                const float netIncomingFlux =
                    solarFluxWattsPerSquareMeter -
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        thermalEmissivity, solidusTemperatureKelvin, clampedSpaceTemperatureKelvin
                    );
                if (netIncomingFlux > 0.0) {
                    const float enthalpyRate =
                        netIncomingFlux * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
                    const float timeToLiquidus = (enthalpyLiquidus - currentEnthalpy) / enthalpyRate;
                    if (remainingSeconds >= timeToLiquidus) {
                        totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                        currentEnthalpy = enthalpyLiquidus;
                        remainingSeconds -= timeToLiquidus;
                    } else {
                        totalNetDeltaEnthalpy += enthalpyRate * remainingSeconds;
                        remainingSeconds = 0.0;
                    }
                } else {
                    remainingSeconds = 0.0;
                }
            } else {
                const float effectiveHeatCapacityScale =
                    mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin;
                const float mushTemperatureKelvin =
                    solidusTemperatureKelvin +
                    ((currentEnthalpy - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) *
                        meltingIntervalKelvin;
                const float timeToLiquidus = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperatureKelvin,
                    liquidusTemperatureKelvin,
                    equilibriumTemperatureKelvin,
                    baseCoolingRate / effectiveHeatCapacityScale
                );
                if (remainingSeconds >= timeToLiquidus) {
                    totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                    currentEnthalpy = enthalpyLiquidus;
                    remainingSeconds -= timeToLiquidus;
                } else {
                    hasFinalSinglePhaseStep = true;
                    finalRegimeTemperatureKelvin = mushTemperatureKelvin;
                    finalRegimeCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
                    finalRegimeEnthalpyScale = effectiveHeatCapacityScale;
                }
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy >= enthalpyLiquidus && remainingSeconds > 0.0) {
            hasFinalSinglePhaseStep = true;
            finalRegimeTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
            finalRegimeCoolingRate = baseCoolingRate;
            finalRegimeEnthalpyScale = 1.0;
        }
    }

    // Single call site avoids 7x inlining of the nonlinear radiative solver across Metal/DXIL backends (#133 Pass 2).
    if (hasFinalSinglePhaseStep && remainingSeconds > 0.0) {
        const float finalTemperatureDeltaKelvin = computeSinglePhaseRadiativeTemperatureDeltaKelvinGpu(
            finalRegimeTemperatureKelvin,
            equilibriumTemperatureKelvin,
            finalRegimeCoolingRate,
            remainingSeconds
        );
        totalNetDeltaEnthalpy += finalTemperatureDeltaKelvin * finalRegimeEnthalpyScale;
    }

    netDeltaEnthalpyOut = totalNetDeltaEnthalpy;
    absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
    radiatedEnthalpyOut = absorbedSolarEnthalpy - totalNetDeltaEnthalpy;
}
