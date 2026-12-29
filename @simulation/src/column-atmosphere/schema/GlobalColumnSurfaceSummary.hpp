#pragma once

namespace derivean::simulation::columnAtmosphere {

struct GlobalColumnSurfaceSummary {
    double totalSolidAngle = 0.0;
    double totalSurfaceAreaSquareMeters = 0.0;
    double totalMantleMassKilograms = 0.0;
    double totalMantleEnergyJoules = 0.0;
    double totalBasaltMassKilograms = 0.0;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    double totalCrustalPoreFluidMassKilograms = 0.0;
    double totalSpatialEvaporiteMassKilograms = 0.0;
    double totalCrustalPoreCarbonateSoluteMassKilograms = 0.0;
    double totalCrustalPoreSilicaSoluteMassKilograms = 0.0;
    double totalCrustalPoreHaliteSoluteMassKilograms = 0.0;
    double totalSpatialSurfaceIceMassKilograms = 0.0;
    double totalSpatialVegetationCarbonMassKilograms = 0.0;
    double totalCrustEnergyJoules = 0.0;
    double totalCrustHeatCapacityJoulesPerKelvin = 0.0;
    double meanSurfaceTemperatureKelvin = 300.0;
    double meanCrustTemperatureKelvin = 300.0;
    double meanMantleTemperatureKelvin = 1600.0;
    double meanSurfaceLiquidFraction = 0.0;
    double meanBareBondAlbedo = 0.09;
    double meanSurfaceThermalEmissivity = 0.94;
    double meanBasalHeatFluxWattsPerSquareMeter = 0.0;
    double continentalAreaFraction = 0.0;
    double continentalBioticWeatheringMultiplier = 1.0;
};

} // namespace derivean::simulation::columnAtmosphere
