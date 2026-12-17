#pragma once

#include "radial-mechanics/schema/CellMechanicalMobility.hpp"
#include "radial-mechanics/schema/PrecomputedSpeciesPressure.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::radialMechanics {

// Smooth Costa et al. (2009) error-function rheological transition in [0, 1] across melt fraction.
[[nodiscard]] double computeSmoothFluidMobilityFactor(double liquidVolumeFraction,
                                                      double percolationThreshold) noexcept;

// Computes data-driven effective viscosity and tidal yield factor for one cell from its species masses
// and thermodynamic state (pressure, temperature) without allocating per-cell phase tables.
[[nodiscard]] CellMechanicalMobility evaluateCellMobilityFromSpecies(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations, double pressurePascals,
    double temperatureKelvin, std::span<const PrecomputedSpeciesPressure> precomputedPressures = {}) noexcept;

// Computes only effective shear viscosity [Pa*s] from species masses using caller-cached reference viscosity logs,
// skipping cell-level erf mobility evaluation when only viscosity is required during buoyancy settling substeps.
[[nodiscard]] double evaluateCellEffectiveViscosityFromSpecies(
    std::span<const double> speciesMassesKilograms,
    std::span<const thermodynamics::MaterialEquationOfState* const> speciesEquations,
    std::span<const double> speciesLogLiquidViscosities, std::span<const double> speciesLogSolidReferenceViscosities,
    double pressurePascals, double temperatureKelvin,
    std::span<const PrecomputedSpeciesPressure> precomputedPressures = {},
    std::span<const double> speciesMeltingExpansionFactors = {}) noexcept;

// Computes data-driven effective viscosity and tidal yield factor for every cell from recovered states.
[[nodiscard]] std::expected<std::vector<CellMechanicalMobility>, std::string> computeCellMobilities(
    std::span<const thermodynamics::ThermodynamicState> states, std::span<const thermodynamics::ComponentLaw> laws,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::radialMechanics
