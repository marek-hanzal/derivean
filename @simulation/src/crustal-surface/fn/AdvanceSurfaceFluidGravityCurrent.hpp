#pragma once

#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidRheologyParameters {
    double solidusTemperatureKelvin = 1320.0;
    double liquidusTemperatureKelvin = 1520.0;
    double lockupTemperatureKelvin = 1410.0;
    double lockupCrystalFraction = 0.55;
    double fluidDensityKilogramsPerCubicMeter = 2950.0;
    double liquidViscosityPascalSeconds = 100.0;
    double specificHeatJoulesPerKilogramKelvin = 1150.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double effectiveHeatCapacityJoulesPerKilogramKelvin = 3150.0;
    double thermalEmissivity = 0.92;
};

struct SurfaceFluidTransportWorkspace {
    std::vector<double> thicknessMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> sourceTemperatureKelvin;
    std::vector<double> outflowVolumeCubicMeters;
    std::vector<double> inflowVolumeCubicMeters;
    std::vector<double> incomingEnthalpy;
    std::vector<double> incomingSourceEnthalpy;
    std::vector<double> effectiveViscosityPascalSeconds;
    std::vector<double> outflowRateCubicMetersPerSecond;
    std::vector<std::uint32_t> activeStamp;
    std::uint32_t stampCounter = 0U;
    std::vector<std::uint32_t> activeCells;
    std::vector<std::uint32_t> newlyWettedCells;
};

// Runs explicit conservative finite-volume gravity-current spreading across L_surface Voronoi edges
// driven purely by hydraulic head gradient grad(z_bed + h). Uses viscous Huppert (1982) discharge
// bounded by shallow-fluid inertial gravity-wave flux, Einstein-Roscoe crystal-suspension viscosity,
// and Stefan-Boltzmann radiative cooling until phase lockup or maximumSpreadTimeSeconds.
[[nodiscard]] double advanceSurfaceFluidGravityCurrent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                       double planetRadiusMeters, double radiusSquaredSquareMeters,
                                                       const SurfaceFluidRheologyParameters& rheology,
                                                       std::span<const double> surfaceGravityMetersPerSecondSquared,
                                                       double maximumSpreadTimeSeconds,
                                                       const CrustalSurfaceConfiguration& configuration,
                                                       const CrustalSurfaceState& state,
                                                       SurfaceFluidTransportWorkspace& workspace);

} // namespace derivean::simulation::crustalSurface
