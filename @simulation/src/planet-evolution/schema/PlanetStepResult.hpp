#pragma once

#include "column-fracture/schema/ColumnFractureResult.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::planetEvolution {

struct PlanetStepResult {
    planetColumns::PlanetColumns columns;
    planetColumns::PlanetColumnBalance balance{};
    columnFracture::ColumnFractureStepSummary fracture{};
};

} // namespace derivean::simulation::planetEvolution
