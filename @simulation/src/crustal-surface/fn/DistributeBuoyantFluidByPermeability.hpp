#pragma once

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/schema/CrustalSurfaceState.hpp"
#include "crustal-surface/schema/SurfaceFluidSourceRecord.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustalSurface {

struct SurfaceFluidPermeabilityDistribution {
    std::vector<std::uint32_t> sourceCells;
    std::vector<double> sourceWeights;
};

struct PendingVolatileCondensationDeposit {
    std::uint32_t cellIndex = 0U;
    std::uint8_t volatileSpeciesKey = 0U;
    std::uint32_t sourceColumnIndex = 0U;
    double volumeCubicMeters = 0.0;
};

[[nodiscard]] double computeFourthPowerValue(double value) noexcept;

// Continuous liquid fraction in [0, 1] supporting both broad melting intervals (silicates)
// and sharp phase transitions where solidus == liquidus (pure molecular fluids such as H2O).
[[nodiscard]] double computeFluidLiquidFraction(double temperatureKelvin, double solidusTemperatureKelvin,
                                                double liquidusTemperatureKelvin) noexcept;

// Semi-implicit Stefan-Boltzmann radiative cooling over one transport substep.
[[nodiscard]] double coolSurfaceFluidRadiatively(double initialTemperatureKelvin, double ambientTemperatureKelvin,
                                                 double thicknessMeters, double densityKilogramsPerCubicMeter,
                                                 double specificHeatJoulesPerKilogramKelvin, double emissivity,
                                                 double exposedCrustFraction, double durationSeconds) noexcept;

// Distributes ascending buoyant fluid across a parent mantle column's L_surface child cells strictly
// proportional to continuous area-weighted local hydraulic permeability k_i(damage, strainRate).
// Contains zero per-column orientation heuristics, zero binary fissure switches, and zero radial stencils.
[[nodiscard]] SurfaceFluidPermeabilityDistribution distributeBuoyantFluidByPermeability(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, std::span<const std::uint32_t> childCells,
    const CrustalSurfaceState& state);

// Read-only evaluation of exsolved volatile condensation against the shared pre-commit L_surface snapshot,
// appending per-cell volume deposits for joint order-independent commit.
void accumulateExsolvedVolatileCondensation(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                            const SpeciesPropertyLookup& lookup, double radiusSquaredSquareMeters,
                                            const SurfaceFluidPermeabilityDistribution& distribution,
                                            const SurfaceFluidSourceRecord& record,
                                            const CrustalSurfaceState& preCommitState,
                                            std::vector<PendingVolatileCondensationDeposit>& pendingDepositsOut);

// Canonically sorts and jointly commits all accumulated volatile condensation deposits into Surface Cap,
// guaranteeing bitwise order independence (A->B == B->A) and returning exact total condensed volume [m^3].
[[nodiscard]] double commitAccumulatedVolatileCondensation(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, double radiusSquaredSquareMeters,
    std::vector<PendingVolatileCondensationDeposit>& pendingDepositsInOut, CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
