#pragma once

#include "silicate-strength/constant/StrengthReference.hpp"
#include "silicate-strength/schema/SilicateStrength.hpp"
#include "silicate-thermal/schema/SilicateThermalState.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<SilicateStrength> silicateStrength(
    const SilicateThermalState& thermal, double pressurePascals,
    double durationSeconds = supportDurationSeconds) noexcept;

} // namespace derivean::simulation::planet
