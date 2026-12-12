#pragma once

#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::halogen {

struct PartitionLaw {
    chemistry::Element element;
    double temperatureKelvin;
    double solidToMeltMassFractionRatio;
    double transferGibbsJoulesPerMole;
};

} // namespace derivean::simulation::halogen
