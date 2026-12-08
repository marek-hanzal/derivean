#pragma once

#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"
#include "simulation/material/SpecificEnthalpy.slang"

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
