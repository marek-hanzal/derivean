#pragma once

#include <vector>

namespace derivean::simulation::columnStratigraphy {

// Cached per-column areal mass sums [kg/m^2] across all active horizons (Moho 0 -> activeUnitCount - 1) for evaporite
// and dissolved aqueous pore solutes, maintained alongside derived column aggregates for O(1) unit-stride global
// surface summaries and conservation balance checks.
struct ColumnStratigraphyEvaporiteAndSoluteTotals {
    std::vector<double> evaporiteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;
};

} // namespace derivean::simulation::columnStratigraphy
