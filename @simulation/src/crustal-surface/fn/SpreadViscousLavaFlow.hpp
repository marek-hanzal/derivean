#pragma once

#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct LavaRheologyParameters {
    double solidusKelvin = 1320.0;
    double liquidusKelvin = 1520.0;
    double lockupTemperatureKelvin = 1410.0;
    double lockupCrystalFraction = 0.55;
    double lavaDensityKilogramsPerCubicMeter = 2950.0;
    double liquidViscosityPascalSeconds = 100.0;
    double specificHeatJoulesPerKilogramKelvin = 1150.0;
    double effectiveHeatCapacityJoulesPerKilogramKelvin = 3150.0;
    double emissivity = 0.92;
};

struct LavaSpreadingWorkspace {
    std::vector<double> thicknessMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> outflowVolumeCubicMeters;
    std::vector<double> inflowVolumeCubicMeters;
    std::vector<double> incomingEnthalpy;
    std::vector<double> viscosityPascalSeconds;
    std::vector<double> outflowRateCubicMetersPerSecond;
    std::vector<std::uint32_t> activeStamp;
    std::uint32_t stampCounter = 0U;
    std::vector<std::uint32_t> activeCells;
    std::vector<std::uint32_t> newlyWettedCells;
};

// Runs explicit conservative Huppert (1982) viscous gravity-current spreading with Einstein-Roscoe
// crystal-lockup viscosity and Stefan-Boltzmann radiative solidification across L_surface neighbors.
[[nodiscard]] double runHuppertLavaSpreading(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                             double planetRadiusMeters, double radiusSquared,
                                             const LavaRheologyParameters& rheology,
                                             std::span<const double> surfaceGravity, double maximumSpreadTimeSeconds,
                                             const CrustalSurfaceConfiguration& configuration,
                                             const CrustalSurfaceState& state, LavaSpreadingWorkspace& workspace);

} // namespace derivean::simulation::crustalSurface
