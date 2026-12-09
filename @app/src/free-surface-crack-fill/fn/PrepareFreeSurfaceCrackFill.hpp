#pragma once

#include "free-surface-crack-fill/schema/FreeSurfaceCrackFill.hpp"
#include "thermoelastic-restraint/schema/ThermoelasticSection.hpp"
#include "thermal-load-transfer/schema/ThermalStripRestraint.hpp"

#include <cstddef>
#include <optional>
#include <span>

namespace derivean::application::freeSurfaceCrackFill {

[[nodiscard]] std::optional<FreeSurfaceCrackFill> prepareFreeSurfaceCrackFill(
    std::span<const simulation::thermoelasticRestraint::ThermoelasticSection> strip,
    std::span<const std::size_t> cutSections, const simulation::thermalLoadTransfer::ThermalStripRestraint& restraint);

} // namespace derivean::application::freeSurfaceCrackFill
