#pragma once

#include "silicate-thermal/schema/SilicateThermalState.hpp"

#include <optional>

namespace derivean::simulation::planet {

// The energy reference is the solid at 0 K. Only the dry silicate end member is covered.
[[nodiscard]] std::optional<SilicateThermalState> silicateThermalState(double specificEnergyJoulesPerKilogram,
                                                                       double pressurePascals) noexcept;

} // namespace derivean::simulation::planet
