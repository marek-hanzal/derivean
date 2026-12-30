#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-evolution/schema/PlanetStepInputs.hpp"
#include "planet-evolution/schema/PlanetStepResult.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <string>

namespace derivean::simulation::planetEvolution {

// Direct, DAG-free planetary evolution step over 2D specialized SoA columns.
// Invokes decoupled physical engines in explicit order and enforces exact mass + energy balance before commit.
// advancePlanetColumnsInto reuses existing vector capacities inside resultOut.columns to avoid per-step heap churn
// while preserving strict atomic rollback (committedColumns is never mutated).
[[nodiscard]] std::expected<void, std::string> advancePlanetColumnsInto(
    const planetColumns::PlanetColumns& committedColumns, const time::PhysicalInterval& interval,
    PlanetStepResult& resultOut, const PlanetStepInputs& inputs = {});

[[nodiscard]] std::expected<PlanetStepResult, std::string> advancePlanetColumns(
    const planetColumns::PlanetColumns& committedColumns, const time::PhysicalInterval& interval,
    const PlanetStepInputs& inputs = {});

} // namespace derivean::simulation::planetEvolution
