#pragma once

#include "silicate-strength/constant/StrengthReference.hpp"
#include "silicate-strength/schema/SilicateStrength.hpp"
#include "silicate-thermal/schema/SilicateThermalState.hpp"

#include <optional>

namespace derivean::simulation::planet {

[[nodiscard]] std::optional<SilicateStrength> silicateStrength(
    const SilicateThermalState& thermal, double pressurePascals,
    double durationSeconds = supportDurationSeconds) noexcept;

// Uncapped trial stress for a constant engineering shear rate and fixed material
// properties. A disconnected suspension has only instantaneous viscous stress.
[[nodiscard]] std::optional<double> trialShearStressPascals(const SilicateStrength& strength,
                                                            double initialStressPascals,
                                                            double shearStrainRatePerSecond,
                                                            double durationSeconds) noexcept;

} // namespace derivean::simulation::planet
