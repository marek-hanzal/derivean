#pragma once

#include "inclined-shear-release/schema/InclinedShearConfiguration.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::inclinedShearRelease {

[[nodiscard]] inline bool isValidInclinedShearConfiguration(InclinedShearConfiguration configuration) noexcept {
    return std::isfinite(configuration.massKilograms) && configuration.massKilograms > 0.0 &&
        std::isfinite(configuration.gravityMetersPerSecondSquared) && configuration.gravityMetersPerSecondSquared >= 0.0 &&
        configuration.slopeRadians >= 0.0 && configuration.slopeRadians <= std::numbers::pi / 2.0;
}

} // namespace derivean::simulation::inclinedShearRelease
