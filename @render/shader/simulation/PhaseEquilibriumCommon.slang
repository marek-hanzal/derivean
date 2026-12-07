#pragma once
// Cohesive GPU total-enthalpy phase equilibrium, Roscoe viscosity, optical phase slots, and 3-regime cooling helpers (338 lines).
#include "simulation/RadiativeTransferCommon.slang"

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;    // x = refDensity, y = invRefDensity, z = solidusK, w = liquidusK
    float4 rheologyParameters;          // x = model (0=Newtonian,1=VFT,2=Coulomb,3=Solid), y = vftA/refVisc, z = vftB, w = vftC
    float4 dragAndTemperatureBounds;    // x = basalDrag, y = coulombTangent, z = minTempK, w = maxTempK
    float4 opticalSurfaceAndEmission;   // xyz = linearAlbedo, w = thermalEmissivity
    float4 heatCapacityAndConductivity; // x = specificHeat, y = invVolumetricHeatCap, z = conductivity, w = latentHeat
};

// Critical crystal packing fraction where magma locks rheologically into a solid crust (Roscoe 1952; Costa et al. 2009).
static const float kRheologicalLockupSolidFraction = 0.60;
static const uint kBasaltMaterialIndex = 6u;
static const uint kWaterMaterialIndex = 11u;
static const uint kIceMaterialIndex = 32u;
static const uint kSilicateMagmaMaterialIndex = 33u;

// Resolves the consistent thermodynamic parent slot so conserved enthalpy, latent heat, and column
// reference heat capacity remain invariant as a cell transitions between molten and solid phases.
uint resolveThermodynamicMaterialIndex(
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    if (currentMaterialIndex == kWaterMaterialIndex || currentMaterialIndex == kIceMaterialIndex) {
        return kWaterMaterialIndex;
    }
    const uint baseIndex = currentMaterialIndex & 63u;
    if (baseIndex == kSilicateMagmaMaterialIndex) {
        return kSilicateMagmaMaterialIndex | 64u;
    }
    const GpuMaterialParameters baseMaterial = materialTable[baseIndex];
    const uint baseRheology = uint(baseMaterial.rheologyParameters.x + 0.5);
    if (currentMaterialIndex >= 64u ||
        (baseRheology == 3u && baseMaterial.densityAndThermodynamics.z > 0.0 && baseMaterial.heatCapacityAndConductivity.w > 0.0)) {
        return baseIndex | 64u;
    }
    return currentMaterialIndex;
}

// Prefers an explicitly retained per-cell thermodynamic parent slot when populated (>= 0), falling back
// to inference from the visible/rheological slot for legacy or zero-initialized fixtures (#89).
uint resolveStoredThermodynamicMaterialIndex(
    float storedThermodynamicMaterialIndex,
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable
) {
    if (storedThermodynamicMaterialIndex >= 0.0) {
        const uint storedSlot = min(uint(storedThermodynamicMaterialIndex + 0.5), 127u);
        return resolveThermodynamicMaterialIndex(storedSlot, materialTable);
    }
    return resolveThermodynamicMaterialIndex(currentMaterialIndex, materialTable);
}

// Resolves the liquid (unlocked) and solid (locked) optical material slots for phase-coupled albedo (#83).
void resolvePhaseOpticalMaterialIndices(
    uint thermoMaterialIndex,
    out uint liquidSlotOut,
    out uint solidSlotOut
) {
    const uint baseIndex = thermoMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        liquidSlotOut = kWaterMaterialIndex;
        solidSlotOut = kIceMaterialIndex;
    } else if (baseIndex == kSilicateMagmaMaterialIndex) {
        liquidSlotOut = kSilicateMagmaMaterialIndex | 64u;
        solidSlotOut = kBasaltMaterialIndex;
    } else {
        liquidSlotOut = baseIndex | 64u;
        solidSlotOut = baseIndex;
    }
}

float computeLatentTemperatureEquivalentKelvin(GpuMaterialParameters material) {
    const uint rheologyModel = uint(material.rheologyParameters.x + 0.5);
    if (rheologyModel == 2u ||
        material.densityAndThermodynamics.z <= 0.0 ||
        material.heatCapacityAndConductivity.w <= 0.0 ||
        material.heatCapacityAndConductivity.x <= 0.0) {
        return 0.0;
    }
    return material.heatCapacityAndConductivity.w / material.heatCapacityAndConductivity.x;
}

float computeSpecificEnthalpyEquivalentKelvin(float temperatureKelvin, GpuMaterialParameters material) {
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(material);
    if (latentTemp <= 0.0) {
        return temperatureKelvin;
    }
    const float solidus = material.densityAndThermodynamics.z;
    const float liquidus = max(material.densityAndThermodynamics.w, solidus);
    if (temperatureKelvin <= solidus) {
        return temperatureKelvin;
    }
    if (temperatureKelvin >= liquidus) {
        return temperatureKelvin + latentTemp;
    }
    const float meltFraction = (temperatureKelvin - solidus) / max(liquidus - solidus, 1.0e-6);
    return temperatureKelvin + meltFraction * latentTemp;
}

float computeMinimumSpecificEnthalpyEquivalentKelvin(GpuMaterialParameters material) {
    return computeSpecificEnthalpyEquivalentKelvin(material.dragAndTemperatureBounds.z, material);
}

float computeMaximumSpecificEnthalpyEquivalentKelvin(GpuMaterialParameters material) {
    return computeSpecificEnthalpyEquivalentKelvin(material.dragAndTemperatureBounds.w, material);
}

float computeMobileLiquidFraction(float solidFraction) {
    const float clampedSolid = clamp(solidFraction, 0.0, 1.0);
    if (clampedSolid >= kRheologicalLockupSolidFraction) {
        return 0.0;
    }
    return clamp(1.0 - (clampedSolid / kRheologicalLockupSolidFraction), 0.0, 1.0);
}

// Mandatory equilibration map: conserved specific enthalpy theta -> (T, solidFraction, materialIndex, isLocked).
// Lebrun et al. (2013) Section 2.2 eq. 2-3; Voller & Prakash (1987) enthalpy-porosity formulation.
void equilibratePhaseFromEnthalpy(
    float specificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermoMaterial,
    uint currentMaterialIndex,
    out float temperatureKelvinOut,
    out float solidFractionOut,
    out uint updatedMaterialIndexOut,
    out bool isRheologicallyLockedOut
) {
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const uint rheologyModel = uint(thermoMaterial.rheologyParameters.x + 0.5);
    if (latentTemp <= 0.0) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin;
        solidFractionOut = (rheologyModel == 3u) ? 1.0 : 0.0;
        updatedMaterialIndexOut = currentMaterialIndex;
        isRheologicallyLockedOut = (solidFractionOut >= kRheologicalLockupSolidFraction);
        return;
    }

    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float enthalpySolidus = solidus;
    const float enthalpyLiquidus = liquidus + latentTemp;

    float meltFraction = 1.0;
    if (specificEnthalpyEquivalentKelvin <= enthalpySolidus) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin;
        meltFraction = 0.0;
        solidFractionOut = 1.0;
    } else if (specificEnthalpyEquivalentKelvin >= enthalpyLiquidus) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin - latentTemp;
        meltFraction = 1.0;
        solidFractionOut = 0.0;
    } else {
        const float denominator = max(enthalpyLiquidus - enthalpySolidus, 1.0e-6);
        meltFraction = clamp((specificEnthalpyEquivalentKelvin - enthalpySolidus) / denominator, 0.0, 1.0);
        solidFractionOut = 1.0 - meltFraction;
        temperatureKelvinOut = solidus + meltFraction * (liquidus - solidus);
    }

    isRheologicallyLockedOut = (solidFractionOut >= kRheologicalLockupSolidFraction);
    const uint baseIndex = currentMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        updatedMaterialIndexOut = isRheologicallyLockedOut ? kIceMaterialIndex : kWaterMaterialIndex;
    } else if (baseIndex == kSilicateMagmaMaterialIndex) {
        updatedMaterialIndexOut = isRheologicallyLockedOut ? kBasaltMaterialIndex : (kSilicateMagmaMaterialIndex | 64u);
    } else if (currentMaterialIndex >= 64u || rheologyModel == 1u || rheologyModel == 3u) {
        updatedMaterialIndexOut = isRheologicallyLockedOut ? baseIndex : (baseIndex | 64u);
    } else {
        updatedMaterialIndexOut = currentMaterialIndex;
    }
}

// Preserves differentiated solid rock lithologies (e.g. Basalt, Granite) across surface stepping,
// AMR coupling, shifts, and radiative jumps when a column remains rheologically locked (#95).
uint preserveDifferentiatedSolidMaterialIndex(
    uint previousMaterialIndex,
    float previousSolidFraction,
    uint equilibratedMaterialIndex,
    bool isEquilibratedLocked
) {
    if (isEquilibratedLocked &&
        previousSolidFraction >= kRheologicalLockupSolidFraction &&
        previousMaterialIndex < 64u &&
        previousMaterialIndex != kSilicateMagmaMaterialIndex) {
        return previousMaterialIndex;
    }
    return equilibratedMaterialIndex;
}

// Roscoe (1952) / Costa et al. (2009) suspension viscosity over Giordano et al. (2008) VFT melt viscosity.
float evaluateSuspensionViscosityPascalSeconds(
    GpuMaterialParameters thermoMaterial,
    float temperatureKelvin,
    float solidFraction
) {
    const float clampedSolid = clamp(solidFraction, 0.0, 1.0);
    if (clampedSolid >= kRheologicalLockupSolidFraction) {
        return 1.0e12;
    }
    const uint rheologyModel = uint(thermoMaterial.rheologyParameters.x + 0.5);
    float meltViscosity = 1.0e12;
    if (rheologyModel == 1u) {
        const float clampedTemperature = max(temperatureKelvin, thermoMaterial.rheologyParameters.w + 120.0);
        const float log10Viscosity = clamp(
            thermoMaterial.rheologyParameters.y +
                thermoMaterial.rheologyParameters.z / (clampedTemperature - thermoMaterial.rheologyParameters.w),
            -3.0,
            12.0
        );
        meltViscosity = exp(log10Viscosity * 2.302585093);
    } else if (rheologyModel == 0u) {
        meltViscosity = max(thermoMaterial.rheologyParameters.y, 1.0e-6);
    } else if (rheologyModel == 2u) {
        meltViscosity = max(thermoMaterial.rheologyParameters.y, 0.1);
    }
    if (clampedSolid <= 0.0) {
        return meltViscosity;
    }
    const float mobileFraction = max(1.0 - (clampedSolid / kRheologicalLockupSolidFraction), 1.0e-3);
    return min(meltViscosity * pow(mobileFraction, -2.5), 1.0e12);
}

// Piecewise-exact 3-regime analytical Stefan-Boltzmann radiative enthalpy drop (Liquid -> Mush -> Solid).
// Accumulates regime drops directly without subtracting large FP32 enthalpies, preserving full 60 Hz precision.
float computeRadiativeEnthalpyDropKelvin(
    float initialSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermoMaterial,
    float thermalLayerDepthMeters,
    float spaceTemperatureKelvin,
    float deltaSeconds
) {
    const float emissivity = thermoMaterial.opticalSurfaceAndEmission.w;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || emissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return 0.0;
    }

    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    if (latentTemp <= 0.0) {
        return computeRadiativeTemperatureDropKelvin(
            initialSpecificEnthalpyEquivalentKelvin,
            emissivity,
            invVolHeatCap,
            thermalLayerDepthMeters,
            spaceTemperatureKelvin,
            deltaSeconds
        );
    }

    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float enthalpySolidus = solidus;
    const float enthalpyLiquidus = liquidus + latentTemp;
    const float baseCoolingRate =
        (emissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) /
        thermalLayerDepthMeters;

    float theta = max(initialSpecificEnthalpyEquivalentKelvin, spaceTemperatureKelvin);
    float remainingSeconds = deltaSeconds;
    float totalEnthalpyDrop = 0.0;

    // Regime 1: Fully molten above liquidus.
    if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
        const float temperature = theta - latentTemp;
        const float targetTemp = max(liquidus, spaceTemperatureKelvin);
        float timeToLiquidus = 1.0e38;
        if (temperature > targetTemp && targetTemp == liquidus && liquidus > spaceTemperatureKelvin) {
            const float bgRatio = spaceTemperatureKelvin / temperature;
            const float bgRatioSq = bgRatio * bgRatio;
            const float effRate = baseCoolingRate * max(0.0, 1.0 - bgRatioSq * bgRatioSq);
            if (effRate > 0.0) {
                const float invT3 = 1.0 / (temperature * temperature * temperature);
                const float invTarget3 = 1.0 / (liquidus * liquidus * liquidus);
                timeToLiquidus = (invTarget3 - invT3) / (3.0 * effRate);
            }
        }
        if (remainingSeconds >= timeToLiquidus && targetTemp == liquidus) {
            totalEnthalpyDrop += (theta - enthalpyLiquidus);
            theta = enthalpyLiquidus;
            remainingSeconds -= timeToLiquidus;
        } else {
            totalEnthalpyDrop += computeRadiativeTemperatureDropKelvin(
                temperature, emissivity, invVolHeatCap, thermalLayerDepthMeters, spaceTemperatureKelvin, remainingSeconds
            );
            remainingSeconds = 0.0;
        }
    }

    // Regime 2: Two-phase mush / latent-heat release.
    if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
        const float meltingInterval = liquidus - solidus;
        if (meltingInterval <= 1.0e-4) {
            // Isothermal pure-substance freezing plateau (e.g. Water at 273.15 K).
            if (solidus > spaceTemperatureKelvin) {
                const float flux = computeOutgoingRadiativeFluxWattsPerSquareMeter(emissivity, solidus, spaceTemperatureKelvin);
                const float thetaRate = flux * invVolHeatCap / thermalLayerDepthMeters;
                const float availableLatent = theta - enthalpySolidus;
                const float timeToSolidus = (thetaRate > 0.0) ? (availableLatent / thetaRate) : 1.0e38;
                if (remainingSeconds >= timeToSolidus) {
                    totalEnthalpyDrop += availableLatent;
                    theta = enthalpySolidus;
                    remainingSeconds -= timeToSolidus;
                } else {
                    totalEnthalpyDrop += thetaRate * remainingSeconds;
                    remainingSeconds = 0.0;
                }
            } else {
                remainingSeconds = 0.0;
            }
        } else {
            const float effectiveHeatCapacityScale = 1.0 + latentTemp / meltingInterval;
            const float meltFraction = (theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus);
            const float temperature = solidus + meltFraction * meltingInterval;
            const float targetTemp = max(solidus, spaceTemperatureKelvin);
            const float mushCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
            float timeToSolidus = 1.0e38;
            if (temperature > targetTemp && targetTemp == solidus && solidus > spaceTemperatureKelvin) {
                const float bgRatio = spaceTemperatureKelvin / temperature;
                const float bgRatioSq = bgRatio * bgRatio;
                const float effRate = mushCoolingRate * max(0.0, 1.0 - bgRatioSq * bgRatioSq);
                if (effRate > 0.0) {
                    const float invT3 = 1.0 / (temperature * temperature * temperature);
                    const float invTarget3 = 1.0 / (solidus * solidus * solidus);
                    timeToSolidus = (invTarget3 - invT3) / (3.0 * effRate);
                }
            }
            if (remainingSeconds >= timeToSolidus && targetTemp == solidus) {
                totalEnthalpyDrop += (theta - enthalpySolidus);
                theta = enthalpySolidus;
                remainingSeconds -= timeToSolidus;
            } else {
                const float tempDrop = computeRadiativeTemperatureDropKelvin(
                    temperature,
                    emissivity,
                    invVolHeatCap / effectiveHeatCapacityScale,
                    thermalLayerDepthMeters,
                    spaceTemperatureKelvin,
                    remainingSeconds
                );
                totalEnthalpyDrop += tempDrop * effectiveHeatCapacityScale;
                remainingSeconds = 0.0;
            }
        }
    }

    // Regime 3: Fully solid below solidus.
    if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
        totalEnthalpyDrop += computeRadiativeTemperatureDropKelvin(
            theta, emissivity, invVolHeatCap, thermalLayerDepthMeters, spaceTemperatureKelvin, remainingSeconds
        );
    }

    return min(totalEnthalpyDrop, max(0.0, initialSpecificEnthalpyEquivalentKelvin - spaceTemperatureKelvin));
}
