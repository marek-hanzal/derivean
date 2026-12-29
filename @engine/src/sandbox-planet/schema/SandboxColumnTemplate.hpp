#pragma once

namespace derivean::engine::sandboxPlanet {

// Data-driven physical column regime template evaluated deterministically across Sandbox planet Voronoi columns.
struct SandboxColumnTemplate {
    double elevationMeters = -3'800.0;
    double waterDepthMeters = 3'800.0;
    double basaltThicknessMeters = 7'000.0;
    double felsicThicknessMeters = 0.0;
    double cratonicKeelThicknessMeters = 0.0;
    double lithosphereThicknessMeters = 90'000.0;
    double mantleTemperatureKelvin = 1'620.0;
    double crustTemperatureKelvin = 520.0;
    double surfaceTemperatureKelvin = 289.0;
    double surfaceHeatFluxWattsPerSquareMeter = 0.065;
    double basalHeatFluxWattsPerSquareMeter = 0.045;
    double crustAgeGigayears = 0.08;
    double coarseSiliciclasticThicknessMeters = 0.0;
    double fineSiliciclasticThicknessMeters = 0.0;
    double carbonateThicknessMeters = 0.0;
    double biogenicCarbonateShareFraction = 0.0;
    double evaporiteThicknessMeters = 0.0;
    double sedimentLithificationFraction = 0.0;
    double poreFluidMassPerSquareMeter = 0.0;
    double brittleDamage = 0.0;
    double glacialErosionDepthMeters = 0.0;
    double surfaceIceFraction = 0.0;
    double surfaceIceMassPerSquareMeter = 0.0;
    double soilThicknessMeters = 0.0;
    double vegetationCarbonKilogramsPerSquareMeter = 0.0;
    double maficVolcanicEdificeThicknessMeters = 0.0;
    double felsicVolcanicEdificeThicknessMeters = 0.0;
    double lithosphereFabric = 0.0;
    double strainRatePerSecond = 0.0;
    double plateVelocityEastMetersPerSecond = 0.0;
    double plateVelocityNorthMetersPerSecond = 0.0;
};

} // namespace derivean::engine::sandboxPlanet
