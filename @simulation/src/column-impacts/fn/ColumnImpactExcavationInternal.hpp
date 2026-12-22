#pragma once

#include "column-impacts/schema/BasinQuadratureSummary.hpp"
#include "column-impacts/schema/ColumnImpactApplicationWorkspace.hpp"
#include "crustal-impacts/schema/ImpactCraterRecord.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstdint>

namespace derivean::simulation::columnImpacts::detail {

[[nodiscard]] BasinQuadratureSummary sampleResolvedBasinFootprintQuadrature(
    const planetColumns::PlanetColumns& columns, std::uint32_t hostCell,
    const crustalImpacts::ImpactCraterRecord& freshCrater, double surfaceGravityMetersPerSecondSquared,
    double characteristicCellSpacingMeters, ColumnImpactApplicationWorkspace& workspace);

} // namespace derivean::simulation::columnImpacts::detail
