#pragma once

#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "column-climate/schema/TwoDimensionalSurfaceWindField.hpp"

namespace derivean::simulation::columnThermal {

// Global radiative, geometric, circulation, and substep-regime state shared across thermal evolution substeps.
struct ThermalEvolutionContext {
    bool atmosphereActive = false;
    double totalSolidAngle = 1.0e-12;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    double meanBareBondAlbedo = 0.0;
    double currentMeanSurfaceTemperatureKelvin = 0.0;
    double initialGreenhouseBlanketingFactor = 1.0;
    bool hasActiveFluidLidMelt = false;
    bool needsThinLidResolution = false;
    bool hasHotAtmosphericMagmaSkin = false;
    bool needsCirculationContrastRefresh = false;
    double coreAreaSquareMeters = 0.0;
    double coreBoundaryLayerThicknessMeters = 0.0;
    double mantleDepthMeters = 0.0;
    double coreHeatCapacityJoulesPerKelvin = 0.0;
    columnClimate::TwoDimensionalSurfaceWindField surfaceWindField{};
    columnClimate::PlanetaryOceanCirculationField oceanCirculationField{};
};

} // namespace derivean::simulation::columnThermal
