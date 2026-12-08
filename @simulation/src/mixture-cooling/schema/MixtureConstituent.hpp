#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"

namespace derivean::simulation::mixtureCooling {

struct MixtureConstituent {
    double massKilograms;
    materialEnthalpy::MaterialEnthalpyProperties enthalpy;
};

} // namespace derivean::simulation::mixtureCooling
