#pragma once

#include "material-enthalpy/schema/MaterialEnthalpyProperties.hpp"
#include "mixture-cooling/schema/MixtureEnthalpyTable.hpp"

#include <optional>
#include <span>

namespace derivean::simulation::mixtureCooling {

// Keep the returned table for all evaluations with the same materials and enthalpy reference.
[[nodiscard]] std::optional<MixtureEnthalpyTable> buildMixtureEnthalpyTable(
    std::span<const materialEnthalpy::MaterialEnthalpyProperties> materials, double referenceTemperatureKelvin
);

} // namespace derivean::simulation::mixtureCooling
