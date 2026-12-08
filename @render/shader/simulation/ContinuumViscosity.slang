#pragma once

#include "material/fn/LiquidWaterViscosity.hpp"
#include "simulation/material/GpuMaterialParameters.slang"
#include "simulation/material/PhaseMaterialIdentity.slang"

// Roscoe (1952) / Costa et al. (2009) suspension viscosity over the liquid constitutive law.
float evaluateSuspensionViscosityPascalSeconds(
    GpuMaterialParameters thermoMaterial,
    uint thermodynamicMaterialIndex,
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
        meltViscosity = thermodynamicMaterialIndex == kWaterMaterialIndex
            ? computeLiquidWaterViscosityPascalSeconds(temperatureKelvin)
            : max(thermoMaterial.rheologyParameters.y, 1.0e-6);
    } else if (rheologyModel == 2u) {
        meltViscosity = max(thermoMaterial.rheologyParameters.y, 0.1);
    }
    if (clampedSolid <= 0.0) {
        return meltViscosity;
    }
    const float mobileFraction = max(1.0 - (clampedSolid / kRheologicalLockupSolidFraction), 1.0e-3);
    return min(meltViscosity * pow(mobileFraction, -2.5), 1.0e12);
}
