#pragma once

#include <glm/vec4.hpp>

namespace derivean::engine::fluidContinuum {

// 100% data-driven continuum fluid physical and optical property row (80 bytes = 5 x float4, std140 GPU-identical).
// Every macroscopic fluid behavior (low-viscosity runoff/rapids, turbid sediment flood, Bingham viscoplastic slurry,
// cooling incandescent silicate melt) emerges strictly from evaluating uniform physical laws on these numeric fields.
struct alignas(16) FluidMaterialPropertyRow {
    // x: densityKilogramsPerCubicMeter [kg/m^3],
    // y: referenceDynamicViscosityPascalSeconds [Pa*s] at referenceTemperatureKelvin,
    // z: viscosityThermalActivationKelvin [K] for Arrhenius temperature dependence,
    // w: referenceTemperatureKelvin [K].
    glm::vec4 densityViscosityActivationReference{1000.0f, 1.0e-3f, 1800.0f, 293.15f};

    // x: yieldStrengthPascals [Pa] (Bingham/Papanastasiou yield threshold; 0 for Newtonian fluid),
    // y: surfaceTensionNewtonsPerMeter [N/m],
    // z: refractiveIndex (dimensionless optical index at 532 nm),
    // w: chromaticDispersionHalfSpread (half-difference between blue 460 nm and red 656 nm indices).
    glm::vec4 yieldTensionRefractiveDispersion{0.0f, 0.0728f, 1.333f, 0.0037f};

    // x: solidusTemperatureKelvin [K],
    // y: liquidusTemperatureKelvin [K],
    // z: radiativeCoolingRatePerSecond [1/s] (thermal relaxation scale for incandescent/heated flows),
    // w: opacityFraction in [0, 1] (0 = transparent dielectric, 1 = optically opaque melt/slurry).
    glm::vec4 thermalPhaseAndCooling{273.15f, 273.15f, 0.0f, 0.0f};

    // xyz: spectral optical absorption coefficient per meter [1/m] (Pope & Fry 1997 / suspended sediment closure),
    // w: particulate volume backscatter coefficient per meter [1/m] (Gordon et al. 1988).
    glm::vec4 spectralAbsorptionAndScattering{0.340f, 0.0434f, 0.00635f, 0.002f};

    // xyz: linear diffuse scattering/crust base albedo in [0, 1],
    // w: base dielectric capillary/crust micro-roughness in [0.035, 1.0].
    glm::vec4 surfaceOpticalProperties{0.055f, 0.058f, 0.052f, 0.055f};
};

static_assert(sizeof(FluidMaterialPropertyRow) == 80U && alignof(FluidMaterialPropertyRow) == 16U);

} // namespace derivean::engine::fluidContinuum
