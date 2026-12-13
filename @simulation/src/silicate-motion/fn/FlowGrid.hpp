#pragma once
#include "planet/schema/PlanetMaterials.hpp"
#include "silicate-motion/schema/FlowSide.hpp"

namespace derivean::simulation::motion {
std::vector<FlowSide> panelSides(const world::WorldGrid& grid, const magma::MantleLayer& surface);
double stableSeconds(const planet::PlanetMaterials& materials);
} // namespace derivean::simulation::motion
