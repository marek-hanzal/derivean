#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/ColumnCrustDifferentiationIncrement.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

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
};

// Accounting of 2D crustal stratigraphy root material returned to the 3D mantle reservoir.
// The 2D L_surface stratigraphy is a surface-crust projection above the authoritative 3D mantle:
// negatively buoyant delaminated roots and thermally ablated sub-lithospheric roots exit the 2D
// crustal projection as recycled mantle material and are explicitly accounted for here.
struct StratigraphicPetrologySummary {
    double delaminatedCrustVolumeCubicMeters = 0.0;
    double delaminatedCrustMassKilograms = 0.0;
    double thermallyAblatedCrustVolumeCubicMeters = 0.0;
    double thermallyAblatedCrustMassKilograms = 0.0;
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
// velocities, deposits newly differentiated 3D crustal increments, applies data-driven EOS Clapeyron
// metamorphism, crustal anatexis, and Rayleigh-Taylor delamination, and recomputes Airy surface elevation.
[[nodiscard]] StratigraphicPetrologySummary evolveCrustalStratigraphy(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    const StratigraphyEvolutionInputs& inputs, double durationSeconds, const CrustalSurfaceConfiguration& configuration,
    CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr);

// Recomputes exact area-centered Airy isostatic elevation + smooth 3D dynamic topography across all L_surface cells.
void refreshCrustalAiryElevations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const SpeciesPropertyLookup& lookup,
                                  std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                  std::span<const double> dynamicTopographyMeters, CrustalSurfaceState& stateInOut,
                                  core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
