#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"
#include "post-impact-initial-state/constant/PostImpactReference.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>
#include <cstdint>

namespace derivean::simulation::postImpact {

inline constexpr double mantleConductivityWattsPerMeterKelvin =
    thermalSphere::referenceThermalSphere.thermalConductivityWattsPerMeterKelvin;
// Davies (2015), Table 2, this study's reference conductivity at the top of the core.
inline constexpr double coreConductivityWattsPerMeterKelvin = 107.0;
inline constexpr double bareSurfaceEmissivity = thermalSphere::referenceThermalSphere.emissivity;
inline constexpr double enthalpyReferenceTemperatureKelvin = 0.0;
inline constexpr std::uint32_t coolingSamplesPerDoubling = 16U;

inline constexpr std::array coolingMaterials{
    materialEnthalpy::MaterialEnthalpyProperties{
        mantleSpecificHeatJoulesPerKilogramKelvin,
        mantleSpecificHeatJoulesPerKilogramKelvin,
        phaseChange::dryPeridotitePhaseChange,
    },
    // The core remains liquid in this experiment. Its enthalpy is sensible heat alone.
    materialEnthalpy::MaterialEnthalpyProperties{
        coreSpecificHeatJoulesPerKilogramKelvin,
        coreSpecificHeatJoulesPerKilogramKelvin,
        {},
    },
};

} // namespace derivean::simulation::postImpact
