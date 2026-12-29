#pragma once

#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Conserved areal mass additions and provenance metadata for surface depositional or extrusive emplacement events.
struct StratigraphicDepositionRequest {
    double maficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double surfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;
    double incomingPoreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double incomingCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double incomingSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double incomingHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    float initialPorosityFraction = 0.0F;
    float initialCementationFraction = 0.0F;
    float depositionLocalizationFraction = 0.0F;
    float transportSourceAzimuthRadians = 0.0F;
    float depositionTimeGigayears = 0.0F;
    std::uint64_t causalHistoryEventIdentifier = 0U;
    bool isExtrusiveCrystallineEmplacement = false;
    bool forceUnconformityBoundary = false;
    bool subaqueousDeposition = false;
    double availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = 0.0;
    double availableSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter = 0.0;
    double availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter = 0.0;
    double availableSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::columnStratigraphy
