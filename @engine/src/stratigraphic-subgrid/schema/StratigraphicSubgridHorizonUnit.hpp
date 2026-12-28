#pragma once

#include "stratigraphic-subgrid/schema/StratigraphicSubgridPoreFluid.hpp"

#include <cstdint>

namespace derivean::engine::stratigraphicSubgrid {

// Single conservatively disaggregated stratigraphic horizon unit on a ~2 km subgrid cell.
// Preserves the exact parent sub-partition invariant (coarseClastic + fineClastic <= maficSilicate + felsicSilicate)
// alongside exact per-constituent mass conservation against PlanetColumns::stratigraphy.
struct StratigraphicSubgridHorizonUnit {
    double maficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double surfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;

    StratigraphicSubgridPoreFluid poreFluid{};

    float porosityFraction = 0.0F;
    float cementationFraction = 1.0F;
    float brittleDamageFraction = 0.0F;
    float fabricCoherenceFraction = 0.0F;
    float fabricStrikeRadians = 0.0F;
    float depositionLocalizationFraction = 0.0F;
    float transportSourceAzimuthRadians = 0.0F;
    float basalUnconformitySharpness = 0.0F;
    float depositionTimeGigayears = 0.0F;
    float temperatureKelvin = 288.0F;
    std::uint64_t causalHistoryEventIdentifier = 0U;
};

} // namespace derivean::engine::stratigraphicSubgrid
