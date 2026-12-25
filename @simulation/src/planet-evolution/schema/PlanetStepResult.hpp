#pragma once

#include "column-aeolian/schema/ColumnAeolianStepSummary.hpp"
#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-biosphere/schema/ColumnBiosphereStepResult.hpp"
#include "column-erosion/schema/ColumnErosionStepSummary.hpp"
#include "column-flexure/schema/ColumnFlexureStepSummary.hpp"
#include "column-fracture/schema/ColumnFractureResult.hpp"
#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::planetEvolution {

struct PlanetStepResult {
    planetColumns::PlanetColumns columns;
    planetColumns::PlanetColumnBalance balance{};
    columnMantle::ColumnMantleStepSummary mantle{};
    columnFracture::ColumnFractureStepSummary fracture{};
    columnTectonics::ColumnTectonicsStepSummary tectonics{};
    columnImpacts::ColumnImpactStepSummary impacts{};
    columnAtmosphere::ColumnAtmosphereStepSummary atmosphere{};
    columnBiosphere::ColumnBiosphereStepSummary biosphere{};
    columnHydrosphere::ColumnHydrosphereStepSummary hydrosphere{};
    columnErosion::ColumnErosionStepSummary erosion{};
    columnAeolian::ColumnAeolianStepSummary aeolian{};
    columnFlexure::ColumnFlexureStepSummary flexure{};
};

} // namespace derivean::simulation::planetEvolution
