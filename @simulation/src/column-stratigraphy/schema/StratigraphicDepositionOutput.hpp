#pragma once

namespace derivean::simulation::columnStratigraphy {

// Strictly conserved surface water and dissolved solute areal mass densities [kg/m^2] drawn from ambient surface
// reservoirs into newly deposited subaqueous pore space during depositOntoColumnStratigraphy.
struct StratigraphicDepositionOutput {
    double withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter = 0.0;
    double withdrawnSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter = 0.0;
    double withdrawnSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter = 0.0;
    double withdrawnSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
