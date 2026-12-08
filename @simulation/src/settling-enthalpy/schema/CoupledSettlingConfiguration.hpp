#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"
#include "radial-segregation/schema/RadialSegregationConfiguration.hpp"

namespace derivean::simulation::settlingEnthalpy {

struct CoupledSettlingConfiguration {
    radialSegregation::RadialSegregationConfiguration sphere;
    materialEnthalpy::MaterialEnthalpyProperties dispersedEnthalpy;
    materialEnthalpy::MaterialEnthalpyProperties carrierEnthalpy;
    double referenceTemperatureKelvin;
    double initialInnerTemperatureKelvin;
    double initialOuterTemperatureKelvin;
};

} // namespace derivean::simulation::settlingEnthalpy
