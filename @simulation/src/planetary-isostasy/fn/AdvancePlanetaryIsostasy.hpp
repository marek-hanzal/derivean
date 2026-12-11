#pragma once

#include "crust-evolution/schema/CrustPlanetState.hpp"
#include "planetary-isostasy/schema/PlanetaryIsostasyPlanetState.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"
#include "tectonic-plates/schema/TectonicPlateCellState.hpp"

#include <span>

namespace derivean::simulation::planetaryIsostasy {

[[nodiscard]] PlanetaryIsostasyPlanetState initializePlanetaryIsostasyState(const sphere::VoronoiSphereGrid& grid);

// Advances planetary Airy+Pratt+dynamic+trench isostasy, gravity-scaled viscoelastic rebound, thin-shell area-weighted
// zero-mean datum centering, and hypsometry atomically into `state`. Continuous through g = 0: centered equilibrium
// elevation matches the g -> 0+ hydrostatic + spherical membrane limit (supporting positive external loads when
// k_i = E * T_e / R^2 > 0, rejecting unsupported static loads when k_i == 0, and defining zero trench equilibrium
// depression for simultaneous zero load and zero stiffness F = 0, k_i = 0 at T_e = 0), while asthenospheric rebound
// freezes centered surface elevation continuously as tau_iso(0) -> +infinity. Requires authoritative `plateCells`
// matching `grid.totalCellCount`. Returns false without mutating `state` on invalid, mismatched, non-finite, or
// unconverged inputs.
[[nodiscard]] bool advancePlanetaryIsostasyPlanetState(
    const sphere::VoronoiSphereGrid& grid, std::span<const secularThermal::SecularThermalCellState> thermalCells,
    std::span<const tectonicPlates::TectonicPlateCellState> plateCells,
    const crustEvolution::CrustPlanetState& crustState, double meanMantlePotentialTemperatureKelvin,
    double surfaceGravityMetersPerSecondSquared, bool enableMantleConvection, bool enablePlanetaryIsostasy,
    double stepDeltaSeconds, PlanetaryIsostasyPlanetState& state);

} // namespace derivean::simulation::planetaryIsostasy
