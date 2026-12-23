#pragma once

#include "column-hydrosphere/schema/ColumnHydrosphereStepSummary.hpp"
#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Solves exact Fill-Spill-Merge water routing across disconnected and merging spherical basins (Barnes, Callaghan &
// Wickert 2021, Earth Surf. Dynam. 9, 105-121) coupled analytically to Airy water-load isostasy in one pass.
// - Dry sub-zero basins with zero inflow remain exact 0.0 kg dry.
// - Disconnected wet basins maintain independent equipotential water surface levels H_b.
// - Overflowing upper basins spill across exact saddle elevation into the steepest under-filled sibling and merge into
//   a shared equipotential sea once all siblings at the saddle fill.
// - When applyCoupledWaterLoadIsostasy is true, updates columns.elevationMeters preserving exact flexural deflection
//   and zero-mean planetary elevation so elevationMeters[i] + waterDepthMeters[i] == H_b identically across every wet
//   column in basin b.
[[nodiscard]] ColumnHydrosphereStepSummary routeBasinFillSpillMerge(
    planetColumns::PlanetColumns& columns, const DepressionMergeTree& mergeTree,
    std::span<const double> inputColumnWaterMassKilograms, bool applyCoupledWaterLoadIsostasy = true,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
