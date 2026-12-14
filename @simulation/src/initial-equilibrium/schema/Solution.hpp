#pragma once
#include "hydrostatic-geometry/schema/HydrostaticGeometry.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"

namespace derivean::simulation::initialEquilibrium {
struct Solution {
    // RadialShell pressure and temperature describe the half-mass location, not the individual tetrahedra.
    hydrostatic::RadialSolution radial;
    hydrostatic::HydrostaticGeometry geometry;
    std::vector<double> pressurePascalsByPoint;
};
} // namespace derivean::simulation::initialEquilibrium
