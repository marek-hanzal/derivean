#pragma once
#include "hydrostatic-geometry/schema/HydrostaticGeometry.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-equilibrium/schema/LayerTotals.hpp"
#include <cstddef>
#include <vector>

namespace derivean::simulation::initialEquilibrium {
struct Solution {
    // The spherical reference is independent of the final 3D geometry and its occupied shell totals.
    hydrostatic::RadialSolution radial;
    hydrostatic::HydrostaticGeometry geometry;
    std::vector<double> pressurePascalsByPoint;
    std::vector<LayerTotals> occupied;
    std::size_t relaxationIterations{};
};
} // namespace derivean::simulation::initialEquilibrium
