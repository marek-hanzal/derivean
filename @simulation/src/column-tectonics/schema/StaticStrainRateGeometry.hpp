#pragma once

#include "column-tectonics/schema/StaticEdgeShearEntry.hpp"
#include "column-tectonics/schema/StaticOrthographicCellStencil.hpp"

#include <vector>

namespace derivean::simulation::columnTectonics {

struct StaticStrainRateGeometry {
    std::vector<StaticOrthographicCellStencil> cellStencils;
    std::vector<StaticEdgeShearEntry> edgeShearEntries;
};

} // namespace derivean::simulation::columnTectonics
