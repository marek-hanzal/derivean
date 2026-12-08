#pragma once

#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/SettlingFaceTransfer.hpp"
#include "settling-enthalpy/schema/SettlingThermalShell.hpp"

#include <optional>

namespace derivean::simulation::settlingEnthalpy {

[[nodiscard]] double computeMixtureDensity(
    const dropletSettling::LiquidSettlingProperties& material, double dispersedVolumeFraction
) noexcept;

[[nodiscard]] double computeCounterflowEnthalpyJoules(
    const CoupledSettlingConfiguration& configuration, double inwardVolumeCubicMeters,
    mixtureCooling::MixtureEquilibrium inner, mixtureCooling::MixtureEquilibrium outer
) noexcept;

[[nodiscard]] double computeShellSettlingHeatJoules(
    double densityContrast, double oldDensity, double innerRadiusMeters, double outerRadiusMeters, double volumeCubicMeters,
    const SettlingFaceTransfer& inner, const SettlingFaceTransfer& outer
) noexcept;

[[nodiscard]] std::optional<SettlingThermalShell> applyShellTransfers(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    const SettlingThermalShell& shell,
    double innerRadiusMeters, double outerRadiusMeters, double volumeCubicMeters,
    const SettlingFaceTransfer& inner, const SettlingFaceTransfer& outer
) noexcept;

} // namespace derivean::simulation::settlingEnthalpy
