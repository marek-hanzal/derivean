#pragma once

#include "column-hydrosphere/schema/ColumnHydrologicDrainageSnapshot.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnHydrosphere {

// Exact Budyko (1974) evaporative index E_actual / P_gross = sqrt(Phi * tanh(1 / Phi) * (1 - exp(-Phi))) in [0, 1].
[[nodiscard]] double evaluateBudykoEvaporativeIndex(double aridityIndex) noexcept;

// Evaluates a read-only, timestep-independent steady-state hydrologic climate, catchment drainage, closed-basin
// evaporite, and terrestrial cryosphere equilibrium snapshot from committed PlanetColumns state without mutating it.
[[nodiscard]] ColumnHydrologicDrainageSnapshot evaluateColumnHydrologicDrainage(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnHydrosphere
