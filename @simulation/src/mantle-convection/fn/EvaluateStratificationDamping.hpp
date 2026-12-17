#pragma once

#include "mantle-convection/schema/MantleConvectionConfiguration.hpp"
#include "matter/schema/MaterialFields.hpp"
#include "thermodynamics/schema/ComponentLaw.hpp"
#include "thermodynamics/schema/ThermodynamicState.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::mantleConvection {

struct IsothermalMixtureDensity {
    double densityKilogramsPerCubicMeter = 0.0;
    double meanThermalExpansionPerKelvin = 0.0;
};

// Evaluates isothermal-isobaric EOS mixture density and mean thermal expansivity of one cell at
// prescribed (pressurePascals, temperatureKelvin) for Anelastic Liquid Approximation buoyancy
// and compositional stratification stability evaluation.
[[nodiscard]] IsothermalMixtureDensity evaluateIsothermalIsobaricDensity(
    const world::MaterialFields& fields, std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t cellIndex,
    double pressurePascals, double temperatureKelvin) noexcept;

// Evaluates data-driven chemical stratification mobility damping in (0, 1] across a radial face
// by comparing isothermal-isobaric EOS mixture densities of lower and upper cells at shared (P_f, T_f).
// Returns 1.0 for compositionally uniform or Rayleigh-Taylor unstable interfaces and suppresses
// vertical mixing across stably stratified chemical boundaries without naming any material.
[[nodiscard]] double computeRadialStratificationDampingFactor(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t lowerCellIndex, std::uint32_t upperCellIndex,
    const MantleConvectionConfiguration& configuration) noexcept;

// Evaluates symmetric compositional continuity min(damping(first, second), damping(second, first)) using a single
// shared isothermal-isobaric EOS density pair evaluation at midpoint (P_f, T_f).
[[nodiscard]] double computeSymmetricStratificationContinuityFactor(
    const world::MaterialFields& fields, std::span<const thermodynamics::ThermodynamicState> states,
    std::span<const thermodynamics::ComponentLaw> laws, std::uint32_t firstCellIndex, std::uint32_t secondCellIndex,
    const MantleConvectionConfiguration& configuration) noexcept;

} // namespace derivean::simulation::mantleConvection
