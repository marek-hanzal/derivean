#pragma once

namespace derivean::engine::mesoscaleIncision {

// Data-driven conserved stratigraphic horizon descriptor matching the frozen ColumnStratigraphy physical schema
// so Phase B plugs directly into PlanetColumns without intermediate reshaping.
struct StratifiedHorizonDescriptor {
    double maficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double surfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;
    double poreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;

    float porosityFraction = 0.0f;
    float cementationFraction = 1.0f;
    float brittleDamageFraction = 0.0f;
    float fabricCoherenceFraction = 0.0f;
    float fabricStrikeRadians = 0.0f;
    float basalUnconformitySharpness = 0.0f;
};

} // namespace derivean::engine::mesoscaleIncision
