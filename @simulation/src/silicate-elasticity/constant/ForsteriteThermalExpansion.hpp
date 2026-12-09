#pragma once

namespace derivean::simulation::silicateElasticity {

// Kajiyoshi & Suzuki (1996), 1200 K measurement. Isotropic linear expansion is one third of the volumetric value.
inline constexpr double forsteriteVolumetricThermalExpansionPerKelvinAt1200Kelvin = 40.5e-6;
inline constexpr double forsteriteLinearThermalExpansionPerKelvinAt1200Kelvin =
    forsteriteVolumetricThermalExpansionPerKelvinAt1200Kelvin / 3.0;

} // namespace derivean::simulation::silicateElasticity
