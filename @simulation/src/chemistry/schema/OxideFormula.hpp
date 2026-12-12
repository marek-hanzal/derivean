#pragma once
#include "chemistry/schema/ElementMasses.hpp"

namespace derivean::simulation::chemistry {

struct OxideFormula {
    Element element;
    const char* formula;
    unsigned elementAtoms;
    unsigned oxygenAtoms;
};

} // namespace derivean::simulation::chemistry
