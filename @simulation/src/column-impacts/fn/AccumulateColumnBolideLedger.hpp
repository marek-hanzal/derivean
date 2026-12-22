#pragma once

#include "column-impacts/schema/ColumnBolideBatchAccumulator.hpp"
#include "column-impacts/schema/ColumnImpactStepSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::simulation::columnImpacts::detail {

void accumulateBolideEventIntoBatch(const ColumnImpactStepSummary& eventSummary, ColumnImpactStepSummary& batchSummary,
                                    ColumnBolideBatchAccumulator& accumulator) noexcept;

void finalizeBolideBatchSummary(const ColumnBolideBatchAccumulator& accumulator,
                                ColumnImpactStepSummary& batchSummary) noexcept;

void commitBolideBatchLedger(planetColumns::PlanetColumns& targetColumns,
                             const ColumnImpactStepSummary& summary) noexcept;

} // namespace derivean::simulation::columnImpacts::detail
