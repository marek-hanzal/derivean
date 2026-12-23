#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>

namespace derivean::simulation::planetColumns {

// Smooth scale-free planetary surface-hydration fraction in [0, 1] shared identically by plate-tectonic hydrothermal
// fault weakening (Tackley 2000; Kohlstedt, Evans & Mackwell 1995) and oceanic elastic-core flexure (Watts 2001;
// Mackwell, Zimmerman & Kohlstedt 1998; Sandwell & Schubert 1992; Wagner & Pruss 2002 IAPWS-95; docs/credits.md).
// Combines accessible silicate-normalized water mass fraction (surface oceans + atmospheric vapor + 25% shallow mantle
// volatile reserve, half-saturation 1e-5) with the liquid-water thermal stability window:
//  - Cold freezing smoothstep [253.15 K, 273.15 K] (0 -> 1): frozen cryospheres (e.g., 210 K Mars) evaluate dry (0.0).
//  - Supercritical steam smoothstep [587.096 K, 647.096 K] (1 -> 0): supercritical Venus evaluates dry (0.0).
// Vacuum Earth analytical controls (enableAtmosphere == false) retain hydrated-Earth reference behavior (1.0).
[[nodiscard]] inline double computePlanetarySurfaceHydrationFraction(
    const PlanetColumns& columns, double planetarySurfaceTemperatureKelvin,
    double precomputedSpatialSurfaceWaterMassKilograms = -1.0) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return 1.0;
    }

    double spatialWaterMassKilograms = precomputedSpatialSurfaceWaterMassKilograms;
    if (spatialWaterMassKilograms < 0.0) {
        world::CompensatedSum waterSum{};
        for (const double columnWater : columns.waterMassKilograms) {
            if (columnWater > 0.0) {
                world::accumulate(waterSum, columnWater);
            }
        }
        spatialWaterMassKilograms = world::combined(waterSum);
    }

    const double silicateMassKilograms =
        std::max(1.0, columns.parameters.totalMassKilograms * (1.0 - columns.parameters.ironMassFraction));
    const double accessibleWaterMassKilograms = std::max(0.0, spatialWaterMassKilograms) +
                                                std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) +
                                                std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms) +
                                                0.25 * std::max(0.0, columns.atmosphere.mantleWaterMassKilograms);
    const double accessibleWaterFraction = accessibleWaterMassKilograms / silicateMassKilograms;
    const double waterInventoryFactor =
        accessibleWaterFraction / (accessibleWaterFraction + hydrationHalfSaturationWaterMassFraction);

    double coldLiquidWaterFactor = 0.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationFreezingUpperTemperatureKelvin) {
        coldLiquidWaterFactor = 1.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationFreezingLowerTemperatureKelvin) {
        const double freezingSpanKelvin =
            planetaryHydrationFreezingUpperTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin;
        const double normalizedFreezing = std::clamp(
            (planetarySurfaceTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin) / freezingSpanKelvin,
            0.0, 1.0);
        coldLiquidWaterFactor = normalizedFreezing * normalizedFreezing * (3.0 - 2.0 * normalizedFreezing);
    }

    double subcriticalLiquidWaterFactor = 1.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationSupercriticalUpperTemperatureKelvin) {
        subcriticalLiquidWaterFactor = 0.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationSupercriticalLowerTemperatureKelvin) {
        const double supercriticalSpanKelvin = planetaryHydrationSupercriticalUpperTemperatureKelvin -
                                               planetaryHydrationSupercriticalLowerTemperatureKelvin;
        const double normalizedSupercritical =
            std::clamp((planetarySurfaceTemperatureKelvin - planetaryHydrationSupercriticalLowerTemperatureKelvin) /
                           supercriticalSpanKelvin,
                       0.0, 1.0);
        subcriticalLiquidWaterFactor =
            1.0 - normalizedSupercritical * normalizedSupercritical * (3.0 - 2.0 * normalizedSupercritical);
    }

    return waterInventoryFactor * coldLiquidWaterFactor * subcriticalLiquidWaterFactor;
}

} // namespace derivean::simulation::planetColumns
