#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/PlateEdgeCrustForcing.hpp"
#include "tectonic-plates/schema/TectonicPlatePlanetState.hpp"

#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::crustEvolution {

// Populate per-edge slab-pull and collisional-resistance forcing inputs for SolvePlateEulerMotion,
// stamped with the current plate identifiers on each edge to prevent stale cross-segmentation reuse.
void fillPlateEdgeCrustForcings(const sphere::VoronoiSphereGrid& grid,
                                const tectonicPlates::TectonicPlatePlanetState& plateState,
                                const CrustPlanetState& crustState, bool enableCrustEvolution,
                                std::vector<tectonicPlates::PlateEdgeCrustForcing>& edgeForcings);

// Populate per-cell Airy-compensated crustal + oceanic/mantle thermal gravitational potential energy [N/m]
// for SolvePlateEulerMotion so elevated continents push outward and hot ridges push downhill toward old basins.
void fillPlateCrustGravitationalPotentials(const sphere::VoronoiSphereGrid& grid,
                                           std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                           const CrustPlanetState& crustState,
                                           double surfaceGravityMetersPerSecondSquared, bool enableCrustEvolution,
                                           std::vector<double>& cellGravitationalPotentialsOut);

// Classify every plate boundary edge into its crustal regime (ridge, continental rift, oceanic subduction,
// continental collision, transform fault) and evaluate transmitted slab-pull force per trench metre.
// When `activeBoundaryEdgeIndices` is non-null (subcycles sharing identical plate segmentation after an initial full
// pass), only those non-interior boundary edges are re-evaluated (including 0 iterations when the subset is empty).
void evaluateCrustBoundaryRolesAndSlabPull(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    const tectonicPlates::TectonicPlatePlanetState& plateState, double surfaceGravityMetersPerSecondSquared,
    bool enableCrustEvolution, CrustPlanetState& crustState,
    const std::vector<std::uint32_t>* activeBoundaryEdgeIndices = nullptr) noexcept;

// Aggregate area-weighted crustal thicknesses, continental area fraction, oceanic/continental ages, and total
// reservoir masses into crustState summary metrics.
void summarizeCrustPlanetState(const sphere::VoronoiSphereGrid& grid, double elapsedEndSeconds,
                               CrustPlanetState& crustState) noexcept;

} // namespace derivean::simulation::crustEvolution
