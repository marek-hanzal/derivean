#pragma once

#include <cstdint>
#include <vector>

namespace derivean::simulation::columnStratigraphy {

// Contiguous unit-stride Structure-of-Arrays storage for one stratigraphic slot index across all Voronoi columns.
struct StratigraphicHorizonLayer {
    std::vector<double> maficSilicateMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> felsicSilicateMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> coarseClasticMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> fineClasticMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> evaporiteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> surfaceIronMassPerAreaKilogramsPerSquareMeter;

    std::vector<double> poreFluidMassPerAreaKilogramsPerSquareMeter;
    std::vector<float> dissolvedCarbonateSoluteFraction;
    std::vector<float> dissolvedSilicaAndIronSoluteFraction;
    std::vector<float> dissolvedHaliteSaltsSoluteFraction;
    std::vector<double> dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter;
    std::vector<double> dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter;

    std::vector<float> porosityFraction;
    std::vector<float> cementationFraction;
    std::vector<float> brittleDamageFraction;
    std::vector<float> fabricCoherenceFraction;
    std::vector<float> fabricStrikeRadians;

    std::vector<float> depositionLocalizationFraction;
    std::vector<float> transportSourceAzimuthRadians;
    std::vector<float> basalUnconformitySharpness;
    std::vector<float> depositionTimeGigayears;
    std::vector<std::uint64_t> causalHistoryEventIdentifier;
};

} // namespace derivean::simulation::columnStratigraphy
