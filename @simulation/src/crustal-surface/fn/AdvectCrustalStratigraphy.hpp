#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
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
    std::span<const double> columnNewLowerCrustThicknessMeters;
    std::span<const std::uint8_t> columnNewLowerCrustSpeciesKeys;
    std::span<const double> columnNewUpperCrustThicknessMeters;
    std::span<const std::uint8_t> columnNewUpperCrustSpeciesKeys;
};

// Conservatively advects the 4-layer crustal stratigraphy on L_surface using solved visco-plastic plate
// velocities, deposits newly differentiated 3D crustal increments, applies data-driven EOS Clapeyron
// metamorphism, crustal anatexis, and Rayleigh-Taylor delamination, and recomputes Airy surface elevation.
void evolveCrustalStratigraphy(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                               const sphericalMultigrid::MantleToSurfaceGridMapping& mapping,
                               const SpeciesPropertyLookup& lookup, const StratigraphyEvolutionInputs& inputs,
                               double durationSeconds, const CrustalSurfaceConfiguration& configuration,
                               CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr);

// Recomputes exact area-centered Airy isostatic elevation + smooth 3D dynamic topography across all L_surface cells.
void refreshCrustalAiryElevations(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                  const SpeciesPropertyLookup& lookup,
                                  std::span<const double> upperMantleDensityKilogramsPerCubicMeter,
                                  std::span<const double> dynamicTopographyMeters, CrustalSurfaceState& stateInOut,
                                  core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
