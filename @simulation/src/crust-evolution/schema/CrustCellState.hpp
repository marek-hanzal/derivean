#pragma once

namespace derivean::simulation::crustEvolution {

// Conserved per-cell crustal mass columns (kg/m^2), enthalpy (J/m^2), BSE-equivalent radiogenic HPE mass (kg/m^2),
// crustal & thermal-plate ages, and derived physical properties.
struct CrustCellState {
    double oceanicBasaltMassPerSquareMeter = 0.0;
    double continentalFelsicMassPerSquareMeter = 0.0;
    double sedimentMassPerSquareMeter = 0.0;
    double crustColumnEnthalpyJoulesPerSquareMeter = 0.0;
    // Conserved per-lithology BSE-equivalent radiogenic HPE mass densities (kg/m^2) so selective spreading,
    // subduction, tectonic erosion, and mafic vs deep-continental delamination move each rock's own HPE.
    double oceanicBasaltRadiogenicMassPerSquareMeter = 0.0;
    double continentalFelsicRadiogenicMassPerSquareMeter = 0.0;
    double sedimentRadiogenicMassPerSquareMeter = 0.0;
    // Derived total crustal radiogenic mass density = basalt + continental + sediment (kg/m^2).
    double crustRadiogenicMassPerSquareMeter = 0.0;
    // Mass-weighted mean rock age of the crustal column (resets on ridge basalt, hotspot basalt, and arc emplacement).
    double lithosphereAgeSeconds = 0.0;
    // Advected thermal cooling age of the underlying oceanic/continental plate (resets only at quench & divergent
    // ridges/rifts; immune to intraplate hotspot lava caps so volcanic seamounts never rejuvenate a mature slab).
    double plateThermalAgeSeconds = 0.0;

    double crustThicknessMeters = 0.0;
    double continentalCrustFraction = 0.0;
    double meanCrustDensityKilogramsPerCubicMeter = 0.0;
    double crustMeanTemperatureKelvin = 0.0;
    double crustRadiogenicHeatFluxWattsPerSquareMeter = 0.0;

    // Step-averaged diagnostic process rates over the most recent accepted substep.
    double hotspotVolcanicFluxKilogramsPerSquareMeterSecond = 0.0;
    double arcMagmatismFluxKilogramsPerSquareMeterSecond = 0.0;
    // Tectonic continental thickening/thinning rate (convergent stacking & lateral spreading, excluding volcanism and
    // delamination).
    double orogenicThickeningRateMetersPerSecond = 0.0;
    // Step-averaged upper-mantle enthalpy change from subducting cold slabs & delaminating roots [W/m^2] (< 0 cooling).
    double slabCoolingHeatFluxWattsPerSquareMeter = 0.0;
};

} // namespace derivean::simulation::crustEvolution
