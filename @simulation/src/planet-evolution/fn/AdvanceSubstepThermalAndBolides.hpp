#pragma once

#include "column-atmosphere/schema/ColumnAtmosphereStepSummary.hpp"
#include "column-climate/schema/StepClimateTransferCache.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "crustal-impacts/schema/PhysicalBolideImpactEvent.hpp"
#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/fn/EvaluatePlanetCoolingRegime.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::simulation::planetEvolution::detail {

// Advances the coupled thermal, atmosphere phase-sync, and bolide impact stream across a single substep, returning
// any deferred post-atmosphere second thermal half interval.
[[nodiscard]] std::expected<time::PhysicalInterval, std::string> advanceSubstepThermalAndBolides(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& substepInterval,
    std::span<const crustalImpacts::PhysicalBolideImpactEvent> substepBolides, bool atmospherePathActiveAtStart,
    const planetColumns::PlanetColumnBalance& substepStartBalance, const PlanetStepInputs& inputs,
    columnImpacts::ColumnImpactStepSummary& impactSummaryInOut,
    columnAtmosphere::ColumnAtmosphereStepSummary& atmosphereSummaryInOut,
    std::vector<double>& newlyCreatedArrivalTimesInOut,
    columnClimate::StepClimateTransferCache* stepClimateCache = nullptr,
    const PlanetCoolingRegimeSummary* precomputedStartRegime = nullptr);

} // namespace derivean::simulation::planetEvolution::detail
