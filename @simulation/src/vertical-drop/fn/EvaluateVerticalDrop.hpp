#pragma once

#include "vertical-drop/schema/VerticalDropReading.hpp"

#include <optional>

namespace derivean::simulation::verticalDrop {

// Release from rest. The fixed floor absorbs the normal impulse and the impact energy.
[[nodiscard]] std::optional<VerticalDropReading> evaluateVerticalDrop(double massKilograms, double clearanceMeters,
    double gravityMetersPerSecondSquared, double elapsedSeconds) noexcept;

} // namespace derivean::simulation::verticalDrop
