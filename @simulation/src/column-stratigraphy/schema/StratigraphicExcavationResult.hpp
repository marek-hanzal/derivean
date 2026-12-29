#pragma once

namespace derivean::simulation::columnStratigraphy {

// Strictly conserved constituent masses [kg/m^2] excavated top-down from the exposed surface horizons of a column.
struct StratigraphicExcavationResult {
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
    double excavatedBulkThicknessMeters = 0.0;
    bool strippedAtLeastOneFullUnit = false;
};

} // namespace derivean::simulation::columnStratigraphy
