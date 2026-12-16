#pragma once

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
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
    double logLiquidViscosity = 4.605170185988092;
    double liquidViscosityPascalSeconds = 100.0;
    double specificHeatJoulesPerKilogramKelvin = 1150.0;
    double latentHeatOfFusionJoulesPerKilogram = 4.0e5;
    double effectiveHeatCapacityJoulesPerKilogramKelvin = 3150.0;
    double thermalEmissivity = 0.92;
};

struct WeightedSurfaceFluidRheologyAccumulator {
    double solidusTemperatureKelvin = 0.0;
    double liquidusTemperatureKelvin = 0.0;
    double lockupCrystalFraction = 0.0;
    double fluidDensityKilogramsPerCubicMeter = 0.0;
    double logLiquidViscosity = 0.0;
    double specificHeatJoulesPerKilogramKelvin = 0.0;
    double latentHeatOfFusionJoulesPerKilogram = 0.0;
    double thermalEmissivity = 0.0;
};

struct SurfaceFluidScheduledInjection {
    double injectTimeSeconds = 0.0;
    double sourceTemperatureKelvin = 1500.0;
    double emergingFluidVolumeCubicMeters = 0.0;
    SurfaceFluidRheologyParameters rheology{};
    std::uint32_t speciesCount = 0U;
    std::array<std::uint32_t, maximumSurfaceFluidSpeciesCount> activeSpeciesSlots{};
    std::array<double, maximumSurfaceFluidSpeciesCount> speciesVolumeFractions{};
    const SurfaceFluidPermeabilityDistribution* distribution = nullptr;
};

struct SurfaceFluidTransportWorkspace {
    std::vector<double> thicknessMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> sourceTemperatureKelvin;
    std::vector<SurfaceFluidRheologyParameters> cellRheology;
    std::vector<std::vector<double>> speciesThicknessMeters;
    std::vector<std::vector<double>> incomingSpeciesVolumeCubicMeters;
    std::vector<WeightedSurfaceFluidRheologyAccumulator> incomingRheology;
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

// Recomputes derived liquid viscosity, lockup temperature, and effective heat capacity from primary rheology fields.
void finalizeSurfaceFluidRheology(SurfaceFluidRheologyParameters& rheology) noexcept;

void accumulateWeightedSurfaceFluidRheology(WeightedSurfaceFluidRheologyAccumulator& target,
                                            const SurfaceFluidRheologyParameters& source, double volumeWeight) noexcept;

void blendSurfaceFluidCellRheology(SurfaceFluidRheologyParameters& target, double retainedWeight,
                                   const WeightedSurfaceFluidRheologyAccumulator& incoming,
                                   double totalWeight) noexcept;

void injectScheduledSurfaceFluidSource(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double radiusSquaredSquareMeters,
                                       const SurfaceFluidScheduledInjection& injection,
                                       SurfaceFluidTransportWorkspace& workspace,
                                       std::vector<std::uint32_t>& mobileCells, std::vector<std::uint32_t>& mobileStamp,
                                       std::uint32_t mobileStampValue);

// Runs explicit conservative finite-volume multi-species gravity-current spreading across L_surface Voronoi edges
// driven purely by hydraulic head gradient grad(z_bed + h) on a shared pre-commit topographic elevation snapshot.
// Supports scheduled forward-in-time injections (including exact 0.0 s in-place emplacement with zero spreading),
// conservative multi-species volume advection, per-cell blended rheology, and CFL substeps down to sub-second scales.
[[nodiscard]] double advanceSurfaceFluidGravityCurrent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                       double planetRadiusMeters, double radiusSquaredSquareMeters,
                                                       std::span<const SurfaceFluidScheduledInjection> injections,
                                                       std::span<const double> surfaceGravityMetersPerSecondSquared,
                                                       double maximumSpreadTimeSeconds,
                                                       const CrustalSurfaceConfiguration& configuration,
                                                       const CrustalSurfaceState& preCommitState,
                                                       SurfaceFluidTransportWorkspace& workspace);

} // namespace derivean::simulation::crustalSurface
