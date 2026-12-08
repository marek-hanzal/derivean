#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"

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
    const float ratio = material.phaseThermalAndOptical.x;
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
    const float rawRatio = material.phaseThermalAndOptical.x;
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
