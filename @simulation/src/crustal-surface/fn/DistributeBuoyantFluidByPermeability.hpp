#pragma once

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

// Conservatively condenses exsolved volatile phases onto cool (temperature < condensation temperature)
// surface cells in Surface Cap strictly continuously in exsolvedVolatileVolumeCubicMeters.
// Returns the total condensed volatile volume [m^3] recorded on L_surface.
[[nodiscard]] double condenseExsolvedVolatilePhase(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                   double radiusSquaredSquareMeters,
                                                   const SurfaceFluidPermeabilityDistribution& distribution,
                                                   const SurfaceFluidSourceRecord& record,
                                                   CrustalSurfaceState& stateInOut);

} // namespace derivean::simulation::crustalSurface
