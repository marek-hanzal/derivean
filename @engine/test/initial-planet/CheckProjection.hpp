#pragma once
#include "hydrostatic-geometry/schema/HydrostaticGeometry.hpp"
#include "initial-planet/schema/Initialization.hpp"

namespace derivean::engine::test {
void checkProjection(const initialPlanet::Initialization& initial,
                     const simulation::hydrostatic::HydrostaticGeometry& reference, unsigned refinements,
                     double entropy);
}
