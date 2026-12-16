#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidTransportSummary {
    double totalRequestedFluidVolumeCubicMeters = 0.0;
    double totalEmplacedFluidVolumeCubicMeters = 0.0;
    double relativeVolumeConservationError = 0.0;
    double totalCondensedVolatileVolumeCubicMeters = 0.0;
    std::uint32_t wettedCellCount = 0U;
};

// Material-agnostic L_surface mobile fluid transport and radiative energy balance solver:
// 1. Distributes ascending/surface-fed mobile fluids strictly by continuous local hydraulic permeability
//    k_i(damage, strainRate) with zero feature-specific orientation stencils or binary switches.
// 2. Transports mobile fluids downhill under hydraulic head grad(z_bed + h) conserving volume to < 1e-12.
// 3. Computes cell radiating thermal flux strictly from conserved deposited enthalpy over cell area and step
//    duration (bounded by blackbody Stefan-Boltzmann power), preventing negligible films from overheating cells.
// 4. Conservatively condenses exsolved volatile species onto cool surface cells strictly continuously.
[[nodiscard]] SurfaceFluidTransportSummary evolveSurfaceFluidTransport(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    std::span<const SurfaceFluidSourceRecord> fluidSources,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double stepDurationSeconds,
    const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
