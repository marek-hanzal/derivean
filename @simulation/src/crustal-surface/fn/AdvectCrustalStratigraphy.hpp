#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/ColumnCrustDifferentiationIncrement.hpp"
#include "crustal-surface/schema/ColumnRecycledCrustMass.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct StratigraphyEvolutionInputs {
    std::span<const double> surfaceGravityMetersPerSecondSquared;
    std::span<const double> lithosphereThicknessMeters;
    std::span<const double> asthenosphereViscosityPascalSeconds;
    std::span<const double> upperMantleTemperatureKelvin;
    std::span<const double> upperMantleDensityKilogramsPerCubicMeter;
    std::span<const double> dynamicTopographyMeters;
    std::span<const ColumnCrustDifferentiationIncrement> columnDifferentiatedCrustIncrements;
    std::span<const double> thermalNegativeBuoyancyMassPerSquareMeter{};
    std::span<const double> thermalNegativeBuoyancyPerThicknessMeter{};
    std::span<const double> fluidMobilityFactors{};
    std::span<const double> upperMantleHorizontalDivergencesPerSecond{};
    std::span<const double> localThermalKeelSurvivalFactors{};
    // Optional double-precision tangent velocity spans bypassing float state rounding (used by frame-invariance
    // checks).
    std::span<const double> plateVelocityEastMetersPerSecondOverride{};
    std::span<const double> plateVelocityNorthMetersPerSecondOverride{};
    // Optional double-precision edge normal speeds [m/s] (oriented firstCell -> secondCell) for exact arc-integrated
    // divergence-free advection verification.
    std::span<const double> edgeNormalSpeedsMetersPerSecondOverride{};
};

// Accounting of 2D crustal stratigraphy root material returned to the 3D mantle reservoir,
// spreading-ridge decompression basalt accreted from the mantle, and cold-slab thermal feedback.
struct StratigraphicPetrologySummary {
    double delaminatedCrustVolumeCubicMeters = 0.0;
    double delaminatedCrustMassKilograms = 0.0;
    double thermallyAblatedCrustVolumeCubicMeters = 0.0;
    double thermallyAblatedCrustMassKilograms = 0.0;
    double subductedCrustVolumeCubicMeters = 0.0;
    double subductedCrustMassKilograms = 0.0;
    double subductionMantleRecycledVolumeCubicMeters = 0.0;
    double subductionMantleRecycledMassKilograms = 0.0;
    double arcEmplacedCrustVolumeCubicMeters = 0.0;
    double arcEmplacedCrustMassKilograms = 0.0;
    double subductedBoundWaterMassKilograms = 0.0;
    double arcRetainedWaterMassKilograms = 0.0;
    double degassedWaterMassKilograms = 0.0;
    double mantleRecycledWaterMassKilograms = 0.0;
    double accretedRidgeBasaltVolumeCubicMeters = 0.0;
    double accretedRidgeBasaltMassKilograms = 0.0;
    double channelFlowTransportedVolumeCubicMeters = 0.0;
    bool channelFlowAttemptedActiveStep = false;
    std::uint32_t channelFlowKktSignViolationCount = 0U;
    std::uint32_t channelFlowDonorClampSubstepCount = 0U;
    std::uint32_t channelFlowAiryOvershootSubstepCount = 0U;
    std::uint32_t channelFlowUnconvergedSubstepCount = 0U;
    double maximumAdvectionVolumeConservationRelativeError = 0.0;
    std::uint32_t activeSubductionTrenchCellCount = 0U;
    std::uint32_t activeVolcanicArcCellCount = 0U;
    double arcFluxFiftyPercentAreaFraction = 0.0;
    double arcFluxNinetyPercentAreaFraction = 0.0;
    std::vector<double> columnColdSlabThermalDeficitJoules;
    std::vector<ColumnRecycledCrustMass> columnRecycledRootMasses;
    std::vector<ColumnRecycledCrustMass> columnSubductionRecycledMasses;
    std::vector<double> columnRidgeAccretedBasaltMassKilograms;
    std::vector<float> cellSubductedCrustFraction;
    std::vector<float> cellSeafloorCreationFraction;
};

// Conservation diagnostics for remapping 3D differentiated column volumes onto L_surface child cells.
struct DifferentiatedCrustDepositSummary {
    double requestedVolumeCubicMeters = 0.0;
    double depositedVolumeBeforeFloatStorageCubicMeters = 0.0;
    double depositedVolumeAfterFloatStorageCubicMeters = 0.0;
    double maximumSourceRelativeErrorBeforeFloat = 0.0;
    double maximumSourceRelativeErrorAfterFloat = 0.0;
};

// Conservatively advects the 4-layer crustal stratigraphy on L_surface using solved visco-plastic plate
// velocities, deposits newly differentiated 3D crustal increments smoothly, applies continuous asymmetric
// subduction + offset arc magmatism, data-driven EOS Clapeyron metamorphism, crustal anatexis, Rayleigh-Taylor
// delamination, and implicit ductile channel-flow collapse, and recomputes Airy surface elevation.
[[nodiscard]] StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr,
    std::vector<double>* trenchFlexuralDrawdownMetersOut = nullptr, bool refreshAiryElevationsAtEnd = true);

// Conservatively aggregates per-surface-cell extensive quantities (mass [kg] or energy [J]) onto coarse L_mantle
// columns using Sinkhorn area-preserving weights (Sinkhorn 1964), preserving exact global sums (< 1e-14) and uniform
// flux-per-area densities without nearest-parent honeycomb area bias.
[[nodiscard]] std::vector<double> aggregateSurfaceCellQuantityToMantleColumns(
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, std::span<const double> cellQuantities);

// Recomputes exact area-centered Airy isostatic elevation + smooth 3D dynamic topography across all L_surface cells.
void refreshCrustalAiryElevations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const SpeciesPropertyLookup& lookup,
                                  std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                  std::span<const double> dynamicTopographyMeters, CrustalSurfaceState& stateInOut,
                                  core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
