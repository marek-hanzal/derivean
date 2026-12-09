#pragma once

#include "free-surface-thermal-load-transfer/schema/FreeSurfaceThermalLoadTransfer.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticRestraint.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"

#include <optional>
#include <span>

namespace derivean::application::freeSurfaceThermalLoadTransfer {

[[nodiscard]] std::optional<FreeSurfaceThermalLoadTransfer> readFreeSurfaceThermalLoadTransfer(
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> channel,
    const simulation::thermoelasticRestraint::ThermoelasticRestraint& intact, double youngModulusPascals,
    double elapsedSeconds);

} // namespace derivean::application::freeSurfaceThermalLoadTransfer
