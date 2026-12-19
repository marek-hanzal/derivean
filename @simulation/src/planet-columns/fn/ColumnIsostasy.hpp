#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::planetColumns {

// Recomputes basalt/felsic thicknesses and exact Airy + Pratt isostatic elevation (zero solid-angle mean).
void computeColumnIsostasy(PlanetColumns& columns) noexcept;

} // namespace derivean::simulation::planetColumns
