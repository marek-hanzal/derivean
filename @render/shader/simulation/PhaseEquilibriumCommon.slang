#pragma once
// Cohesive GPU total-enthalpy phase equilibrium, Roscoe viscosity, optical phase slots, and 3-regime cooling helpers (481 lines).
#include "simulation/RadiativeTransferCommon.slang"

struct GpuMaterialParameters {
    float4 densityAndThermodynamics;    // x = refDensity, y = invRefDensity, z = solidusK, w = liquidusK
    float4 rheologyParameters;          // x = model (0=Newtonian,1=VFT,2=Coulomb,3=Solid), y = vftA/refVisc, z = vftB, w = vftC
    float4 dragAndTemperatureBounds;    // x = basalDrag, y = coulombTangent, z = minTempK, w = maxTempK
    float4 opticalSurfaceAndEmission;   // xyz = linearAlbedo, w = thermalEmissivity
    float4 heatCapacityAndConductivity; // x = specificHeat, y = invVolumetricHeatCap, z = conductivity, w = latentHeat
    float4 phaseThermalParameters;      // x = solidSpecificHeatCapacityRatio (c_p,solid / c_p,reference), yzw = reserved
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
    const uint baseIndex = currentMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        return kWaterMaterialIndex;
    }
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

// Resolves the liquid (unlocked) and solid (locked) optical material slots for phase-coupled albedo and emissivity (#83, #118).
// Preserves a valid differentiated solid rock slot (e.g. Granite or Basalt over a Peridotite thermodynamic parent) when active.
void resolvePhaseOpticalMaterialIndices(
    uint thermoMaterialIndex,
    uint currentMaterialIndex,
    StructuredBuffer<GpuMaterialParameters> materialTable,
    out uint liquidSlotOut,
    out uint solidSlotOut
) {
    const uint baseIndex = thermoMaterialIndex & 63u;
    if (baseIndex == kWaterMaterialIndex || baseIndex == kIceMaterialIndex) {
        liquidSlotOut = kWaterMaterialIndex;
        solidSlotOut = kIceMaterialIndex;
    } else {
        const bool currentIsValidSolid =
            (currentMaterialIndex < 64u) &&
            (currentMaterialIndex != kSilicateMagmaMaterialIndex) &&
            (currentMaterialIndex != kWaterMaterialIndex) &&
            (currentMaterialIndex != kIceMaterialIndex) &&
            (uint(materialTable[currentMaterialIndex].rheologyParameters.x + 0.5) == 3u);
        if (baseIndex == kSilicateMagmaMaterialIndex) {
            liquidSlotOut = kSilicateMagmaMaterialIndex | 64u;
            solidSlotOut = currentIsValidSolid ? currentMaterialIndex : kBasaltMaterialIndex;
        } else {
            liquidSlotOut = baseIndex | 64u;
            solidSlotOut = currentIsValidSolid ? currentMaterialIndex : baseIndex;
        }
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

// Solid-to-reference isobaric specific heat ratio c_p,solid / c_p,reference
// (Feistel & Wagner 2006 IAPWS-06 for H2O Ice Ih 2097 / 4182 J/(kg*K); Schon 2015 for solid rocks).
float computeSolidSpecificHeatCapacityRatio(GpuMaterialParameters material) {
    if (computeLatentTemperatureEquivalentKelvin(material) <= 0.0) {
        return 1.0;
    }
    const float ratio = material.phaseThermalParameters.x;
    return (ratio > 0.0) ? ratio : 1.0;
}

float computeSolidusSpecificEnthalpyEquivalentKelvin(GpuMaterialParameters material) {
    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(material);
    return solidHeatCapacityRatio * material.densityAndThermodynamics.z;
}

float computeLiquidEnthalpyOffsetKelvin(GpuMaterialParameters material) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(material);
    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(material);
    const float solidusTemperatureKelvin = material.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(material.densityAndThermodynamics.w, solidusTemperatureKelvin);
    return latentTemperatureEquivalent -
           0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
}

float computeLiquidusSpecificEnthalpyEquivalentKelvin(GpuMaterialParameters material) {
    const float solidusTemperatureKelvin = material.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(material.densityAndThermodynamics.w, solidusTemperatureKelvin);
    return liquidusTemperatureKelvin + computeLiquidEnthalpyOffsetKelvin(material);
}

float computeMushEffectiveHeatCapacityRatio(GpuMaterialParameters material) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(material);
    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(material);
    const float solidusTemperatureKelvin = material.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(material.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    if (meltingIntervalKelvin <= 1.0e-4) {
        return 1.0;
    }
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    return mushSensibleHeatCapacityRatio + (latentTemperatureEquivalent / meltingIntervalKelvin);
}

float computeTemperatureRateFromEnthalpyRate(
    float specificEnthalpyEquivalentKelvin,
    float enthalpyRateKelvinPerSecond,
    GpuMaterialParameters material
) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(material);
    if (latentTemperatureEquivalent <= 0.0) {
        return enthalpyRateKelvinPerSecond;
    }
    const float rawRatio = material.phaseThermalParameters.x;
    const float solidHeatCapacityRatio = (rawRatio > 0.0) ? rawRatio : 1.0;
    const float solidusTemperatureKelvin = material.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(material.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float solidusEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float liquidusEnthalpy = liquidusTemperatureKelvin + liquidEnthalpyOffset;
    if (specificEnthalpyEquivalentKelvin <= solidusEnthalpy) {
        return enthalpyRateKelvinPerSecond / solidHeatCapacityRatio;
    }
    if (specificEnthalpyEquivalentKelvin >= liquidusEnthalpy) {
        return enthalpyRateKelvinPerSecond;
    }
    const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    if (meltingIntervalKelvin <= 1.0e-4) {
        return 0.0;
    }
    const float mushEffectiveHeatCapacityRatio =
        0.5 * (solidHeatCapacityRatio + 1.0) + (latentTemperatureEquivalent / meltingIntervalKelvin);
    return enthalpyRateKelvinPerSecond / mushEffectiveHeatCapacityRatio;
}

float computeSpecificEnthalpyEquivalentKelvin(float temperatureKelvin, GpuMaterialParameters material) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(material);
    if (latentTemperatureEquivalent <= 0.0) {
        return temperatureKelvin;
    }
    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(material);
    const float solidusTemperatureKelvin = material.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(material.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float solidusEnthalpy = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float liquidusEnthalpy = liquidusTemperatureKelvin + liquidEnthalpyOffset;
    if (temperatureKelvin <= solidusTemperatureKelvin) {
        return solidHeatCapacityRatio * temperatureKelvin;
    }
    if (temperatureKelvin >= liquidusTemperatureKelvin) {
        return temperatureKelvin + liquidEnthalpyOffset;
    }
    const float meltFraction =
        (temperatureKelvin - solidusTemperatureKelvin) / max(liquidusTemperatureKelvin - solidusTemperatureKelvin, 1.0e-6);
    return solidusEnthalpy + meltFraction * (liquidusEnthalpy - solidusEnthalpy);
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

// Mandatory equilibration map: conserved piecewise specific enthalpy theta = H / c_p,ref -> (T, solidFraction, materialIndex, isLocked).
// Lebrun et al. (2013) Section 2.2 eq. 2-3; Voller & Prakash (1987); Feistel & Wagner (2006) for solid Ice Ih c_p.
void equilibratePhaseFromEnthalpy(
    float specificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermoMaterial,
    uint currentMaterialIndex,
    out float temperatureKelvinOut,
    out float solidFractionOut,
    out uint updatedMaterialIndexOut,
    out bool isRheologicallyLockedOut
) {
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const uint rheologyModel = uint(thermoMaterial.rheologyParameters.x + 0.5);
    if (latentTemperatureEquivalent <= 0.0) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin;
        solidFractionOut = (rheologyModel == 3u) ? 1.0 : 0.0;
        updatedMaterialIndexOut = currentMaterialIndex;
        isRheologicallyLockedOut = (solidFractionOut >= kRheologicalLockupSolidFraction);
        return;
    }

    const float solidHeatCapacityRatio = computeSolidSpecificHeatCapacityRatio(thermoMaterial);
    const float solidusTemperatureKelvin = thermoMaterial.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(thermoMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float enthalpySolidus = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float enthalpyLiquidus = liquidusTemperatureKelvin + liquidEnthalpyOffset;

    float meltFraction = 1.0;
    if (specificEnthalpyEquivalentKelvin <= enthalpySolidus) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin / solidHeatCapacityRatio;
        meltFraction = 0.0;
        solidFractionOut = 1.0;
    } else if (specificEnthalpyEquivalentKelvin >= enthalpyLiquidus) {
        temperatureKelvinOut = specificEnthalpyEquivalentKelvin - liquidEnthalpyOffset;
        meltFraction = 1.0;
        solidFractionOut = 0.0;
    } else {
        const float denominator = max(enthalpyLiquidus - enthalpySolidus, 1.0e-6);
        meltFraction = clamp((specificEnthalpyEquivalentKelvin - enthalpySolidus) / denominator, 0.0, 1.0);
        solidFractionOut = 1.0 - meltFraction;
        temperatureKelvinOut = solidusTemperatureKelvin + meltFraction * (liquidusTemperatureKelvin - solidusTemperatureKelvin);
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
// Uses the caller-supplied optical-phase thermalEmissivity rather than the thermodynamic parent slot (#118).
// Accumulates regime drops directly without subtracting large FP32 enthalpies, preserving full 60 Hz precision.
float computeRadiativeEnthalpyDropKelvin(
    float initialSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermoMaterial,
    float thermalEmissivity,
    float thermalLayerDepthMeters,
    float spaceTemperatureKelvin,
    float deltaSeconds
) {
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || thermalEmissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return 0.0;
    }

    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    if (latentTemp <= 0.0) {
        return computeRadiativeTemperatureDropKelvin(
            initialSpecificEnthalpyEquivalentKelvin,
            thermalEmissivity,
            invVolHeatCap,
            thermalLayerDepthMeters,
            spaceTemperatureKelvin,
            deltaSeconds
        );
    }

    const float rawSolidRatio = thermoMaterial.phaseThermalParameters.x;
    const float solidHeatCapacityRatio = (rawSolidRatio > 0.0) ? rawSolidRatio : 1.0;
    const float solidusTemperatureKelvin = thermoMaterial.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin = max(thermoMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float enthalpySolidus = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float liquidEnthalpyOffset =
        latentTemp - 0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float enthalpyLiquidus = liquidusTemperatureKelvin + liquidEnthalpyOffset;
    const float spaceSpecificEnthalpy = (spaceTemperatureKelvin <= solidusTemperatureKelvin)
        ? (solidHeatCapacityRatio * spaceTemperatureKelvin)
        : ((spaceTemperatureKelvin >= liquidusTemperatureKelvin)
               ? (spaceTemperatureKelvin + liquidEnthalpyOffset)
               : (enthalpySolidus +
                  ((spaceTemperatureKelvin - solidusTemperatureKelvin) /
                   max(liquidusTemperatureKelvin - solidusTemperatureKelvin, 1.0e-6)) *
                      (enthalpyLiquidus - enthalpySolidus)));
    const float baseCoolingRate =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) /
        thermalLayerDepthMeters;

    float theta = max(initialSpecificEnthalpyEquivalentKelvin, spaceSpecificEnthalpy);
    float remainingSeconds = deltaSeconds;
    float totalEnthalpyDrop = 0.0;

    // Regime 1: Fully molten above liquidus (c_p = c_p,liquid = c_p,reference).
    if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
        const float temperature = theta - liquidEnthalpyOffset;
        const float targetTemperature = max(liquidusTemperatureKelvin, spaceTemperatureKelvin);
        float timeToLiquidus = 1.0e38;
        if (temperature > targetTemperature && targetTemperature == liquidusTemperatureKelvin &&
            liquidusTemperatureKelvin > spaceTemperatureKelvin) {
            const float backgroundRatio = spaceTemperatureKelvin / temperature;
            const float backgroundRatioSquared = backgroundRatio * backgroundRatio;
            const float effectiveRate = baseCoolingRate * max(0.0, 1.0 - backgroundRatioSquared * backgroundRatioSquared);
            if (effectiveRate > 0.0) {
                const float inverseTemperatureCubed = 1.0 / (temperature * temperature * temperature);
                const float inverseTargetCubed =
                    1.0 / (liquidusTemperatureKelvin * liquidusTemperatureKelvin * liquidusTemperatureKelvin);
                timeToLiquidus = (inverseTargetCubed - inverseTemperatureCubed) / (3.0 * effectiveRate);
            }
        }
        if (remainingSeconds >= timeToLiquidus && targetTemperature == liquidusTemperatureKelvin) {
            totalEnthalpyDrop += (theta - enthalpyLiquidus);
            theta = enthalpyLiquidus;
            remainingSeconds -= timeToLiquidus;
        } else {
            totalEnthalpyDrop += computeRadiativeTemperatureDropKelvin(
                temperature, thermalEmissivity, invVolHeatCap, thermalLayerDepthMeters, spaceTemperatureKelvin, remainingSeconds
            );
            remainingSeconds = 0.0;
        }
    }

    // Regime 2: Two-phase mush / latent-heat release.
    if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
        const float meltingInterval = liquidusTemperatureKelvin - solidusTemperatureKelvin;
        if (meltingInterval <= 1.0e-4) {
            // Isothermal pure-substance freezing plateau (e.g. Water at 273.15 K, L_f = 333,500 J/kg).
            if (solidusTemperatureKelvin > spaceTemperatureKelvin) {
                const float flux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
                    thermalEmissivity, solidusTemperatureKelvin, spaceTemperatureKelvin
                );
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
            const float effectiveHeatCapacityScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
            const float meltFraction = (theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus);
            const float temperature = solidusTemperatureKelvin + meltFraction * meltingInterval;
            const float targetTemperature = max(solidusTemperatureKelvin, spaceTemperatureKelvin);
            const float mushCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
            float timeToSolidus = 1.0e38;
            if (temperature > targetTemperature && targetTemperature == solidusTemperatureKelvin &&
                solidusTemperatureKelvin > spaceTemperatureKelvin) {
                const float backgroundRatio = spaceTemperatureKelvin / temperature;
                const float backgroundRatioSquared = backgroundRatio * backgroundRatio;
                const float effectiveRate = mushCoolingRate * max(0.0, 1.0 - backgroundRatioSquared * backgroundRatioSquared);
                if (effectiveRate > 0.0) {
                    const float inverseTemperatureCubed = 1.0 / (temperature * temperature * temperature);
                    const float inverseTargetCubed =
                        1.0 / (solidusTemperatureKelvin * solidusTemperatureKelvin * solidusTemperatureKelvin);
                    timeToSolidus = (inverseTargetCubed - inverseTemperatureCubed) / (3.0 * effectiveRate);
                }
            }
            if (remainingSeconds >= timeToSolidus && targetTemperature == solidusTemperatureKelvin) {
                totalEnthalpyDrop += (theta - enthalpySolidus);
                theta = enthalpySolidus;
                remainingSeconds -= timeToSolidus;
            } else {
                const float temperatureDrop = computeRadiativeTemperatureDropKelvin(
                    temperature,
                    thermalEmissivity,
                    invVolHeatCap / effectiveHeatCapacityScale,
                    thermalLayerDepthMeters,
                    spaceTemperatureKelvin,
                    remainingSeconds
                );
                totalEnthalpyDrop += temperatureDrop * effectiveHeatCapacityScale;
                remainingSeconds = 0.0;
            }
        }
    }

    // Regime 3: Fully solid below solidus (c_p = c_p,solid = solidHeatCapacityRatio * c_p,reference).
    if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
        const float solidTemperatureKelvin = theta / solidHeatCapacityRatio;
        const float solidTemperatureDropKelvin = computeRadiativeTemperatureDropKelvin(
            solidTemperatureKelvin,
            thermalEmissivity,
            invVolHeatCap / solidHeatCapacityRatio,
            thermalLayerDepthMeters,
            spaceTemperatureKelvin,
            remainingSeconds
        );
        totalEnthalpyDrop += solidTemperatureDropKelvin * solidHeatCapacityRatio;
    }

    return min(totalEnthalpyDrop, max(0.0, initialSpecificEnthalpyEquivalentKelvin - spaceSpecificEnthalpy));
}
