#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "mixture-radial-cooling/schema/CompactMixtureCoolingShell.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingIteration.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingShell.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureRadialCooling {

// Commits enthalpy only after the conductive and radiative fluxes satisfy local equilibrium.
[[nodiscard]] std::optional<double> advanceMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<MixtureCoolingShell> shells,
    std::span<MixtureCoolingIteration> iteration, double surfaceResistanceSquareMeterKelvinsPerWatt, double emissivity,
    double stepSeconds, double absorbedPowerWattsPerSquareMeter = 0.0) noexcept;

[[nodiscard]] std::optional<double> advanceMixtureRadialCooling(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<const MixtureCoolingShell> geometry,
    std::span<CompactMixtureCoolingShell> shells, std::span<MixtureCoolingIteration> iteration,
    std::span<const double> regionalEnthalpy, double surfaceResistance, double emissivity, double stepSeconds,
    double absorbedPower = 0.0) noexcept;

// Conduct and radiate after the convective component has already been advanced.
[[nodiscard]] std::optional<double> advanceMixtureRadialConduction(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<MixtureCoolingShell> shells,
    std::span<MixtureCoolingIteration> iteration, double surfaceResistance, double emissivity,
    double stepSeconds) noexcept;

[[nodiscard]] std::optional<double> advanceMixtureRadialConduction(
    const mixtureCooling::MixtureEnthalpyTable& enthalpyTable, std::span<const MixtureCoolingShell> geometry,
    std::span<CompactMixtureCoolingShell> shells, std::span<MixtureCoolingIteration> iteration,
    std::span<const double> regionalEnthalpy, double surfaceResistance, double emissivity, double stepSeconds,
    double absorbedPower) noexcept;

} // namespace derivean::simulation::mixtureRadialCooling
