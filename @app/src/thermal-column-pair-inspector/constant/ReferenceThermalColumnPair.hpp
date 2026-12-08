#pragma once

#include "orbit/time/constant/DesktopTimeJumpPresets.hpp"
#include "thermal-column-pair/schema/ThermalColumnPairConfiguration.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <cmath>

namespace derivean::application::ui {

[[nodiscard]] inline simulation::thermalColumnPair::ThermalColumnPairConfiguration makeReferenceThermalColumnPair() {
    auto material = simulation::thermalSphere::referenceThermalSphere;
    material.convection.reset();
    const double diffusivity = material.thermalConductivityWattsPerMeterKelvin /
        (material.densityKilogramsPerCubicMeter * material.specificHeatCapacityJoulesPerKilogramKelvin);
    // Choose the cube side as the sensible diffusion length over one Julian year.
    // Halving the numerical substep changes the tracked one-year results by less than 0.5%.
    return {material, std::sqrt(diffusivity * orbit::secondsPerJulianYear),
        material.initialTemperatureKelvin, material.phaseChange.liquidusKelvin, orbit::secondsPerJulianYear / 64.0};
}

} // namespace derivean::application::ui
