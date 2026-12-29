#pragma once

namespace derivean::simulation::columnStratigraphy {

// Authoritative per-column aggregate totals and depth-integrated moments evaluated in one deterministic pass across
// all active horizons (Moho 0 -> exposed surface activeUnitCount - 1).
struct ColumnStratigraphyDerivedSummary {
    double maficMassPerAreaKilogramsPerSquareMeter = 0.0;
    double felsicMassPerAreaKilogramsPerSquareMeter = 0.0;
    double coarseClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double fineClasticMassPerAreaKilogramsPerSquareMeter = 0.0;
    double carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = 0.0;
    double evaporiteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double surfaceIronMassPerAreaKilogramsPerSquareMeter = 0.0;
    double poreFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;
    double dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter = 0.0;

    double totalThicknessMeters = 0.0;
    double totalMassPerAreaKilogramsPerSquareMeter = 0.0;
    // Exact depth-integrated overburden moment sum_u h_u * (W_above,u + 0.5 * M_u) [kg/m] for symmetric layered GPE.
    double hydrostaticMomentKilogramsPerMeter = 0.0;
    double thermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double upperHalfThermalResistanceSquareMeterKelvinPerWatt = 0.0;
    double sedimentLithificationFraction = 0.0;

    // Compatible crystalline-reference thicknesses [m] for downstream bulk consumers.
    double maficSilicateReferenceThicknessMeters = 0.0;
    double felsicReferenceThicknessMeters = 0.0;
    double evaporiteReferenceThicknessMeters = 0.0;

    // Surface exposure summary averaged across the exposed upper mask depth [m].
    float exposedThicknessMeters = 0.0F;
    float exposedCrystallineMaficFraction = 0.0F;
    float exposedCrystallineFelsicFraction = 0.0F;
    float exposedCoarseClasticFraction = 0.0F;
    float exposedFineClasticFraction = 0.0F;
    float exposedCarbonateFraction = 0.0F;
    float exposedEvaporiteFraction = 0.0F;
    float exposedPorosityFraction = 0.0F;
    float exposedCementationFraction = 1.0F;
    float exposedBrittleDamageFraction = 0.0F;
};

} // namespace derivean::simulation::columnStratigraphy
