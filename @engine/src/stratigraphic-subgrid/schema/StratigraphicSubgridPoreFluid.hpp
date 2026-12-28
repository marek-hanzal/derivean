#pragma once

namespace derivean::engine::stratigraphicSubgrid {

// Conserved pore-fluid areal mass density and dissolved reactive solute fractions carried by one disaggregated
// stratigraphic subgrid horizon unit.
struct StratigraphicSubgridPoreFluid {
    double carrierFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    float dissolvedCarbonateSoluteFraction = 0.0F;
    float dissolvedSilicaAndIronSoluteFraction = 0.0F;
    float dissolvedHaliteSaltsSoluteFraction = 0.0F;
    float dissolvedTraceReactiveSoluteFraction = 0.0F;
};

} // namespace derivean::engine::stratigraphicSubgrid
