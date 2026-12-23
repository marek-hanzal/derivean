#pragma once

namespace derivean::simulation::columnThermal {

// Global radiative, geometric, and substep-regime state shared across thermal evolution substeps.
struct ThermalEvolutionContext {
    bool atmosphereActive = false;
    double totalSolidAngle = 1.0e-12;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    double meanBareBondAlbedo = 0.0;
    double currentMeanSurfaceTemperatureKelvin = 0.0;
    double currentMeridionalHeatTransportFactor = 0.0;
    double initialGreenhouseBlanketingFactor = 1.0;
    bool hasActiveFluidLidMelt = false;
    bool needsThinLidResolution = false;
    bool hasHotAtmosphericMagmaSkin = false;
    double coreAreaSquareMeters = 0.0;
    double coreBoundaryLayerThicknessMeters = 0.0;
    double mantleDepthMeters = 0.0;
    double coreHeatCapacityJoulesPerKelvin = 0.0;
};

} // namespace derivean::simulation::columnThermal
