#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/SettlingThermalShell.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::settlingEnthalpy {

[[nodiscard]] std::array<mixtureCooling::MixtureConstituent, 2> shellConstituents(
    const CoupledSettlingConfiguration& configuration, double dispersedVolumeFraction, double shellVolumeCubicMeters
) noexcept;

[[nodiscard]] std::optional<SettlingThermalShell> equilibrateSettlingShell(
    const CoupledSettlingConfiguration& configuration, double shellVolumeCubicMeters, double dispersedVolumeFraction,
    double thermalEnthalpyJoules, double depositedHeatJoules
) noexcept;

} // namespace derivean::simulation::settlingEnthalpy
