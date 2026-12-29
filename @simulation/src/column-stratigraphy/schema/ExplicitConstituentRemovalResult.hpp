#pragma once

namespace derivean::simulation::columnStratigraphy {

// Strictly conserved exact areal mass densities [kg/m^2] actually removed from stratigraphic horizons and liberated
// from their pore space by removeExplicitConstituentsTopDownFromColumnStratigraphy. Callers must credit destinations
// strictly from these actual removed totals rather than pre-clamped requests.
struct ExplicitConstituentRemovalResult {
    double removedMaficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedFelsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedCoarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedFineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedCarbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedEvaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double removedSurfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;
    double liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
