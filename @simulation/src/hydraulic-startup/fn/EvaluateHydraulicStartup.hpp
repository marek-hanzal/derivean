#pragma once

#include "hydraulic-startup/schema/HydraulicStartupReadings.hpp"

#include <optional>

namespace derivean::simulation::hydraulicStartup {

// Integrate a signed constant pressure head against linear resistance from rest.
[[nodiscard]] std::optional<HydraulicStartupReadings> evaluateHydraulicStartup(
    double pressureHeadPascals, double inertanceKilogramsPerMeterToTheFourth,
    double resistancePascalSecondsPerCubicMeter, double elapsedSeconds
) noexcept;

} // namespace derivean::simulation::hydraulicStartup
