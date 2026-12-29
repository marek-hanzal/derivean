#pragma once

#include <cstdint>

namespace derivean::simulation::columnStratigraphy {

// Single conserved stratigraphic horizon unit ordered from basal Moho (0) to exposed free surface
// (activeUnitCount - 1). Siliciclastic grain partitions (coarseClastic + fineClastic) form a strict sub-partition
// of (maficSilicate + felsicSilicate) so silicate mass and thermal enthalpy are never double-counted.
struct StratigraphicHorizonUnit {
    // Authoritative conserved solid constituent areal mass densities [kg/m^2].
    double maficSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicSilicateMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double surfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;

    // Conserved pore / bound fluid areal mass density [kg/m^2], derived IUPAC solute mass fractions in [0, w_max],
    // and authoritative double-precision conserved dissolved solute areal mass densities [kg/m^2] (CaCO3(aq),
    // SiO2(aq), NaCl(aq)). Keeping the float fractions in place preserves downstream @engine subgrid ABI compatibility
    // while double-precision areal masses eliminate float32 drift across merge, advection, and diagenesis.
    double poreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    float dissolvedCarbonateSoluteFraction = 0.0F;
    float dissolvedSilicaAndIronSoluteFraction = 0.0F;
    float dissolvedHaliteSaltsSoluteFraction = 0.0F;
    double dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;

    // Physical diagenetic, metamorphic, and mechanical state.
    float porosityFraction = 0.0F;
    float cementationFraction = 1.0F;
    float brittleDamageFraction = 0.0F;
    float fabricCoherenceFraction = 0.0F;
    float fabricStrikeRadians = 0.0F;

    // Causal provenance and sub-cell spatial moments for downstream conservative disaggregation.
    float depositionLocalizationFraction = 0.0F;
    float transportSourceAzimuthRadians = 0.0F;
    float basalUnconformitySharpness = 0.0F;
    float depositionTimeGigayears = 0.0F;
    std::uint64_t causalHistoryEventIdentifier = 0U;
};

} // namespace derivean::simulation::columnStratigraphy
