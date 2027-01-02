#pragma once

#include "astronomy/schema/PlanetaryAstronomyState.hpp"
#include "surface-thermal-cycle/constant/SurfaceThermalCycleConstants.hpp"
#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::surfaceThermalCycle {

// Pure physical inputs for deterministic Day-Time seasonal and diurnal surface temperature evaluation at one
// planetary location. Contains strictly continuous physical state (zero named geological entities or material enums).
struct SurfaceThermalCycleInputs {
    double annualMeanSurfaceTemperatureKelvin = 288.15;
    core::Vector3Double surfaceDirectionUnit{1.0, 0.0, 0.0};
    simulation::astronomy::PlanetaryAstronomyState astronomy{};
    double orbitalPeriodSeconds = earthTropicalYearSeconds;
    double solarEclipseVisibleFraction = 1.0;

    bool atmosphereActive = false;
    double surfacePressurePascals = 0.0;
    double atmosphericSpecificHeatJoulesPerKilogramKelvin = referenceDryAirSpecificHeatJoulesPerKilogramKelvin;
    double surfaceGravityMetersPerSecondSquared = 9.80665;
    double greenhouseBlanketingFactor = 1.0;
    double surfaceSolarTransmittance = 1.0;
    double cloudCoverFraction = 0.0;
    double waterVaporPartialPressurePascals = 0.0;
    double environmentalLapseRateKelvinPerMeter = 0.0;

    double surfaceBondAlbedo = 0.25;
    double surfaceFluidDepthMeters = 0.0;
    double surfaceIceCoverFraction = 0.0;
    double snowMassKilogramsPerSquareMeter = 0.0;
    double poreMoistureFraction = 0.0;
    double canopyCoverFraction = 0.0;
    double surfaceSilicateMeltFraction = 0.0;
    double regionalSurfaceFluidAreaFraction = 0.0;
    double atmosphericMoistureSupplyFraction = 0.0;
};

} // namespace derivean::engine::surfaceThermalCycle
