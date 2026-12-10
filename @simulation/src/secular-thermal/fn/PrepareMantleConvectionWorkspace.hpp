#pragma once

#include "secular-thermal/schema/MantleConvectionWorkspace.hpp"
#include "sphere/type/VoronoiSphereGrid.hpp"

namespace derivean::simulation::secularThermal {

// Prepares or refreshes cached SCVT edge ratios, 6-tap gather stencils, and solver scratch buffers.
void prepareMantleConvectionWorkspace(
    const sphere::VoronoiSphereGrid& grid,
    MantleConvectionWorkspace& workspace
);

} // namespace derivean::simulation::secularThermal
