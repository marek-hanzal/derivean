#pragma once

#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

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
    double spreadDurationSeconds = 0.0;
    double sourceTemperatureKelvin = 1500.0;
    double emergingFluidVolumeCubicMeters = 0.0;
    SurfaceFluidRheologyParameters rheology{};
    std::uint32_t speciesCount = 0U;
    std::array<std::uint32_t, maximumSurfaceFluidSpeciesCount> activeSpeciesSlots{};
    std::array<double, maximumSurfaceFluidSpeciesCount> speciesVolumeFractions{};
    const SurfaceFluidPermeabilityDistribution* distribution = nullptr;
};

struct SurfaceFluidGravityCurrentOutcome {
    double elapsedSpreadSeconds = 0.0;
    double unfinishedMobileFluidVolumeCubicMeters = 0.0;
    double unfinishedSpreadDurationSeconds = 0.0;
    std::uint32_t unfinishedFluidComponentCount = 0U;
    std::uint32_t unspreadPositiveDurationSourceCount = 0U;
};

struct SurfaceFluidTransportWorkspace {
    std::vector<double> thicknessMeters;
    std::vector<double> freeSurfaceMeters;
    std::vector<double> temperatureKelvin;
    std::vector<double> sourceTemperatureKelvin;
    std::vector<SurfaceFluidRheologyParameters> cellRheology;
    std::size_t activeSpeciesCount = 0U;
    std::vector<std::uint8_t> activeSpeciesKeys;
    std::vector<double> speciesThicknessMeters;
    std::vector<std::uint8_t> isActive;
    std::vector<std::uint8_t> isPendingMobile;
    std::vector<double> pendingRemainingTimeSeconds;
    std::vector<std::uint32_t> activeCells;
};

[[nodiscard]] inline bool surfaceFluidRheologyPrimaryFieldsEqual(const SurfaceFluidRheologyParameters& left,
                                                                 const SurfaceFluidRheologyParameters& right) noexcept {
    return left.solidusTemperatureKelvin == right.solidusTemperatureKelvin &&
           left.liquidusTemperatureKelvin == right.liquidusTemperatureKelvin &&
           left.lockupCrystalFraction == right.lockupCrystalFraction &&
           left.fluidDensityKilogramsPerCubicMeter == right.fluidDensityKilogramsPerCubicMeter &&
           left.logLiquidViscosity == right.logLiquidViscosity &&
           left.specificHeatJoulesPerKilogramKelvin == right.specificHeatJoulesPerKilogramKelvin &&
           left.latentHeatOfFusionJoulesPerKilogram == right.latentHeatOfFusionJoulesPerKilogram &&
           left.thermalEmissivity == right.thermalEmissivity;
}

inline void accumulateWeightedSurfaceFluidRheology(WeightedSurfaceFluidRheologyAccumulator& target,
                                                   const SurfaceFluidRheologyParameters& source,
                                                   double volumeWeight) noexcept {
    target.solidusTemperatureKelvin += volumeWeight * source.solidusTemperatureKelvin;
    target.liquidusTemperatureKelvin += volumeWeight * source.liquidusTemperatureKelvin;
    target.lockupCrystalFraction += volumeWeight * source.lockupCrystalFraction;
    target.fluidDensityKilogramsPerCubicMeter += volumeWeight * source.fluidDensityKilogramsPerCubicMeter;
    target.logLiquidViscosity += volumeWeight * source.logLiquidViscosity;
    target.specificHeatJoulesPerKilogramKelvin += volumeWeight * source.specificHeatJoulesPerKilogramKelvin;
    target.latentHeatOfFusionJoulesPerKilogram += volumeWeight * source.latentHeatOfFusionJoulesPerKilogram;
    target.thermalEmissivity += volumeWeight * source.thermalEmissivity;
}

// Recomputes derived liquid viscosity, lockup temperature, and effective heat capacity from primary rheology fields.
inline void finalizeSurfaceFluidRheology(SurfaceFluidRheologyParameters& rheology) noexcept {
    rheology.solidusTemperatureKelvin = std::max(rheology.solidusTemperatureKelvin, 1.0);
    rheology.liquidusTemperatureKelvin =
        std::max(rheology.liquidusTemperatureKelvin, rheology.solidusTemperatureKelvin);
    rheology.lockupCrystalFraction = std::clamp(rheology.lockupCrystalFraction, 0.25, 0.90);
    const double meltingBandKelvin = rheology.liquidusTemperatureKelvin - rheology.solidusTemperatureKelvin;
    rheology.lockupTemperatureKelvin =
        meltingBandKelvin > 0.0
            ? (rheology.liquidusTemperatureKelvin - rheology.lockupCrystalFraction * meltingBandKelvin)
            : rheology.solidusTemperatureKelvin;
    rheology.fluidDensityKilogramsPerCubicMeter = std::max(rheology.fluidDensityKilogramsPerCubicMeter, 1.0);
    rheology.liquidViscosityPascalSeconds = std::max(std::exp(rheology.logLiquidViscosity), 1.0e-6);
    rheology.specificHeatJoulesPerKilogramKelvin = std::max(rheology.specificHeatJoulesPerKilogramKelvin, 100.0);
    rheology.latentHeatOfFusionJoulesPerKilogram = std::max(rheology.latentHeatOfFusionJoulesPerKilogram, 0.0);
    rheology.effectiveHeatCapacityJoulesPerKilogramKelvin =
        rheology.specificHeatJoulesPerKilogramKelvin +
        (meltingBandKelvin > 0.0 ? (rheology.latentHeatOfFusionJoulesPerKilogram / meltingBandKelvin) : 0.0);
    rheology.thermalEmissivity = std::clamp(rheology.thermalEmissivity, 0.1, 1.0);
}

inline void blendSurfaceFluidCellRheology(SurfaceFluidRheologyParameters& target, double retainedWeight,
                                          const WeightedSurfaceFluidRheologyAccumulator& incoming,
                                          double totalWeight) noexcept {
    if (!(totalWeight > 0.0)) {
        return;
    }
    const double inverseWeight = 1.0 / totalWeight;
    target.solidusTemperatureKelvin =
        (retainedWeight * target.solidusTemperatureKelvin + incoming.solidusTemperatureKelvin) * inverseWeight;
    target.liquidusTemperatureKelvin =
        (retainedWeight * target.liquidusTemperatureKelvin + incoming.liquidusTemperatureKelvin) * inverseWeight;
    target.lockupCrystalFraction =
        (retainedWeight * target.lockupCrystalFraction + incoming.lockupCrystalFraction) * inverseWeight;
    target.fluidDensityKilogramsPerCubicMeter =
        (retainedWeight * target.fluidDensityKilogramsPerCubicMeter + incoming.fluidDensityKilogramsPerCubicMeter) *
        inverseWeight;
    target.logLiquidViscosity =
        (retainedWeight * target.logLiquidViscosity + incoming.logLiquidViscosity) * inverseWeight;
    target.specificHeatJoulesPerKilogramKelvin =
        (retainedWeight * target.specificHeatJoulesPerKilogramKelvin + incoming.specificHeatJoulesPerKilogramKelvin) *
        inverseWeight;
    target.latentHeatOfFusionJoulesPerKilogram =
        (retainedWeight * target.latentHeatOfFusionJoulesPerKilogram + incoming.latentHeatOfFusionJoulesPerKilogram) *
        inverseWeight;
    target.thermalEmissivity = (retainedWeight * target.thermalEmissivity + incoming.thermalEmissivity) * inverseWeight;
    finalizeSurfaceFluidRheology(target);
}

void injectScheduledSurfaceFluidSource(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                       double radiusSquaredSquareMeters, std::span<const double> bedElevationMeters,
                                       const SurfaceFluidScheduledInjection& injection,
                                       SurfaceFluidTransportWorkspace& workspace, std::vector<std::uint8_t>& isMobile,
                                       std::vector<std::uint32_t>& mobileCells, std::size_t& mobileCellCountInOut,
                                       double& maximumMobileThicknessMetersInOut, bool trackSparseMobileList);

// Runs explicit conservative finite-volume multi-species gravity-current spreading across L_surface Voronoi edges
// driven purely by hydraulic head gradient grad(z_bed + h) on a shared pre-commit topographic elevation snapshot.
// Integrates spatially independent and temporally separated currents with independent per-component CFL substeps
// and substep budgets, dynamically merging fronts on Voronoi edge contact, and reports any unfinished mobile volume.
[[nodiscard]] SurfaceFluidGravityCurrentOutcome advanceSurfaceFluidGravityCurrent(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double planetRadiusMeters,
    double radiusSquaredSquareMeters, std::span<const SurfaceFluidScheduledInjection> injections,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double maximumSpreadTimeSeconds,
    const CrustalSurfaceConfiguration& configuration, const CrustalSurfaceState& preCommitState,
    SurfaceFluidTransportWorkspace& workspace, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
