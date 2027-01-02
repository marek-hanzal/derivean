#pragma once

#include "fluid-continuum/constant/FluidContinuumConstants.hpp"
#include "fluid-continuum/schema/FluidMaterialCatalog.hpp"

#include <algorithm>
#include <cmath>
#include <glm/common.hpp>

namespace derivean::engine::fluidContinuum {

// Populates the canonical 100% data-driven continuum fluid property table.
// Sources: Pope & Fry (1997); Daimon & Masumura (2007); Gordon et al. (1988); Pollack et al. (1973);
// Papanastasiou (1987) (docs/credits.md).
[[nodiscard]] inline FluidMaterialCatalog buildDefaultFluidMaterialCatalog() noexcept {
    FluidMaterialCatalog catalog{};

    // Row 0: Low-viscosity clear dielectric aqueous fluid (n = 1.333, Daimon & Masumura 2007 dispersion +/-0.0037).
    catalog.rows[diluteAqueousFluidRowIndex] = FluidMaterialPropertyRow{
        .densityViscosityActivationReference = {1000.0f, 1.0e-3f, 1800.0f, 293.15f},
        .yieldTensionRefractiveDispersion = {0.0f, 0.0728f, 1.333f, 0.0037f},
        .thermalPhaseAndCooling = {273.15f, 273.15f, 0.0f, 0.0f},
        .spectralAbsorptionAndScattering = {0.340f, 0.0434f, 0.00635f, 0.002f},
        .surfaceOpticalProperties = {0.055f, 0.058f, 0.052f, 0.055f},
    };

    // Row 1: Sediment-laden turbid suspension (higher density, mild shear resistance, stronger particulate scatter).
    catalog.rows[sedimentLadenSuspensionRowIndex] = FluidMaterialPropertyRow{
        .densityViscosityActivationReference = {1320.0f, 0.065f, 2100.0f, 293.15f},
        .yieldTensionRefractiveDispersion = {6.0f, 0.070f, 1.350f, 0.0024f},
        .thermalPhaseAndCooling = {273.15f, 273.15f, 0.0f, 0.55f},
        .spectralAbsorptionAndScattering = {0.95f, 0.72f, 0.58f, 0.085f},
        .surfaceOpticalProperties = {0.22f, 0.17f, 0.12f, 0.11f},
    };

    // Row 2: Dense Bingham viscoplastic debris slurry (moderate viscosity + finite yield strength arresting on low
    // slopes).
    catalog.rows[viscoplasticSlurryRowIndex] = FluidMaterialPropertyRow{
        .densityViscosityActivationReference = {1850.0f, 4.5f, 2800.0f, 293.15f},
        .yieldTensionRefractiveDispersion = {180.0f, 0.062f, 1.420f, 0.0008f},
        .thermalPhaseAndCooling = {273.15f, 273.15f, 0.0f, 0.94f},
        .spectralAbsorptionAndScattering = {3.8f, 3.3f, 2.9f, 0.24f},
        .surfaceOpticalProperties = {0.16f, 0.12f, 0.09f, 0.26f},
    };

    // Row 3: High-temperature viscous silicate melt (Pollack et al. 1973 n = 1.53; Arrhenius stiffening on cooling).
    catalog.rows[incandescentSilicateMeltRowIndex] = FluidMaterialPropertyRow{
        .densityViscosityActivationReference = {2700.0f, 120.0f, 16000.0f, 1420.0f},
        .yieldTensionRefractiveDispersion = {450.0f, 0.35f, 1.530f, 0.0f},
        .thermalPhaseAndCooling = {1240.0f, 1450.0f, 0.015f, 1.0f},
        .spectralAbsorptionAndScattering = {18.0f, 20.0f, 22.0f, 0.0f},
        .surfaceOpticalProperties = {0.065f, 0.062f, 0.060f, 0.34f},
    };

    catalog.activeRowCountAndReserved.x = 4U;
    return catalog;
}

// Continuous parameter interpolation between two data-driven fluid material rows (log-space viscosity interpolation).
[[nodiscard]] inline FluidMaterialPropertyRow interpolateFluidMaterialRows(const FluidMaterialPropertyRow& rowZero,
                                                                           const FluidMaterialPropertyRow& rowOne,
                                                                           float blendWeight) noexcept {
    const float clampedWeight = std::clamp(blendWeight, 0.0f, 1.0f);
    const float logViscosityZero = std::log(std::max(rowZero.densityViscosityActivationReference.y, 1.0e-6f));
    const float logViscosityOne = std::log(std::max(rowOne.densityViscosityActivationReference.y, 1.0e-6f));
    const float interpolatedViscosity = std::exp(glm::mix(logViscosityZero, logViscosityOne, clampedWeight));

    FluidMaterialPropertyRow result{};
    result.densityViscosityActivationReference = glm::mix(rowZero.densityViscosityActivationReference,
                                                          rowOne.densityViscosityActivationReference, clampedWeight);
    result.densityViscosityActivationReference.y = interpolatedViscosity;
    result.yieldTensionRefractiveDispersion =
        glm::mix(rowZero.yieldTensionRefractiveDispersion, rowOne.yieldTensionRefractiveDispersion, clampedWeight);
    result.thermalPhaseAndCooling =
        glm::mix(rowZero.thermalPhaseAndCooling, rowOne.thermalPhaseAndCooling, clampedWeight);
    result.spectralAbsorptionAndScattering =
        glm::mix(rowZero.spectralAbsorptionAndScattering, rowOne.spectralAbsorptionAndScattering, clampedWeight);
    result.surfaceOpticalProperties =
        glm::mix(rowZero.surfaceOpticalProperties, rowOne.surfaceOpticalProperties, clampedWeight);
    return result;
}

} // namespace derivean::engine::fluidContinuum
