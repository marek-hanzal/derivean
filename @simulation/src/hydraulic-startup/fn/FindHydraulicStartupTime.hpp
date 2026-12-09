#pragma once

#include <optional>

namespace derivean::simulation::hydraulicStartup {

// Find when flow from rest has transported a positive target volume.
[[nodiscard]] std::optional<double> findHydraulicStartupTimeSeconds(
    double pressureHeadPascals, double inertanceKilogramsPerMeterToTheFourth,
    double resistancePascalSecondsPerCubicMeter, double targetVolumeCubicMeters
) noexcept;

} // namespace derivean::simulation::hydraulicStartup
