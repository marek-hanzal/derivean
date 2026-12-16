#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceConfiguration.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "spherical-multigrid/schema/SphericalGridHierarchy.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <array>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidTransportSummary {
    double totalRequestedFluidVolumeCubicMeters = 0.0;
    double totalEmplacedFluidVolumeCubicMeters = 0.0;
    double relativeVolumeConservationError = 0.0;
    double totalRequestedVolatileVolumeCubicMeters = 0.0;
    double totalCondensedVolatileVolumeCubicMeters = 0.0;
    double totalUncondensedVolatileVolumeCubicMeters = 0.0;
    double unfinishedMobileFluidVolumeCubicMeters = 0.0;
    double unfinishedSpreadDurationSeconds = 0.0;
    std::uint32_t unfinishedFluidComponentCount = 0U;
    std::uint32_t unspreadPositiveDurationSourceCount = 0U;
    std::array<double, maximumIndexedSpeciesKey> emplacedVolumeBySpeciesCubicMeters{};
    std::uint32_t wettedCellCount = 0U;
    bool anySurfaceCapCompacted = false;
};

// Decays prior-step residual surface fluid radiative heat flux over stepDurationSeconds using each cell's
// actual EOS surface-cap thermal emissivity and volumetric heat capacity (rho * c_p).
void decayResidualSurfaceFluidHeatFlux(const SpeciesPropertyLookup& lookup, double stepDurationSeconds,
                                       CrustalSurfaceState& stateInOut, core::WorkQueue* workQueue = nullptr) noexcept;

// Material-agnostic L_surface multi-species mobile fluid transport and radiative energy balance solver:
// 1. Distributes ascending/surface-fed mobile fluids strictly by continuous local hydraulic permeability
//    k_i(damage, strainRate) with zero feature-specific orientation stencils or binary switches.
// 2. Evaluates all simultaneous exsolved volatile condensations from the same pre-commit snapshot and commits
//    them canonically so concurrent A->B and B->A are bitwise identical with full volatile accounting.
// 3. Solves all simultaneous mobile fluid sources in one coupled multi-species gravity-current pass on the shared
//    pre-commit topographic elevation snapshot, conserving every species volume individually to < 1e-12.
// 4. Computes cell radiating thermal flux strictly from conserved deposited enthalpy over cell area and step
//    duration (bounded by blackbody Stefan-Boltzmann power), and uniformly compacts Surface Cap stratigraphy.
[[nodiscard]] SurfaceFluidTransportSummary evolveSurfaceFluidTransport(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
    const sphericalMultigrid::MantleToSurfaceGridMapping& mapping, const SpeciesPropertyLookup& lookup,
    std::span<const SurfaceFluidSourceRecord> fluidSources,
    std::span<const double> surfaceGravityMetersPerSecondSquared, double stepDurationSeconds,
    const CrustalSurfaceConfiguration& configuration, CrustalSurfaceState& stateInOut,
    bool decayPriorResidualHeatFlux = true, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::crustalSurface
