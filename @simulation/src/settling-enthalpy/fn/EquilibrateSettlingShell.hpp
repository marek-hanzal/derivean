#pragma once

#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"
#include "settling-enthalpy/schema/SettlingThermalShell.hpp"

#include <array>
#include <optional>

namespace derivean::simulation::settlingEnthalpy {

[[nodiscard]] std::optional<mixtureCooling::MixtureEnthalpyTable> buildSettlingEnthalpyTable(
    const CoupledSettlingConfiguration& configuration, double referenceTemperatureKelvin
);

[[nodiscard]] std::array<mixtureCooling::MixtureConstituent, 2> shellConstituents(
    const CoupledSettlingConfiguration& configuration, double dispersedVolumeFraction, double shellVolumeCubicMeters
) noexcept;

[[nodiscard]] std::optional<SettlingThermalShell> equilibrateSettlingShell(
    const CoupledSettlingConfiguration& configuration, const mixtureCooling::MixtureEnthalpyTable& enthalpyTable,
    double shellVolumeCubicMeters, double dispersedVolumeFraction, double thermalEnthalpyJoules, double depositedHeatJoules,
    std::size_t upperKnotHint = 0
) noexcept;

} // namespace derivean::simulation::settlingEnthalpy
