#include "hydraulic-startup/fn/FindHydraulicStartupTime.hpp"

#include "hydraulic-startup/fn/EvaluateHydraulicStartup.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::hydraulicStartup {

std::optional<double> findHydraulicStartupTimeSeconds(
    double pressureHeadPascals, double inertanceKilogramsPerMeterToTheFourth,
    double resistancePascalSecondsPerCubicMeter, double targetVolumeCubicMeters
) noexcept {
    if (!std::isfinite(pressureHeadPascals) || pressureHeadPascals <= 0.0 ||
        !std::isfinite(inertanceKilogramsPerMeterToTheFourth) || inertanceKilogramsPerMeterToTheFourth <= 0.0 ||
        !std::isfinite(resistancePascalSecondsPerCubicMeter) || resistancePascalSecondsPerCubicMeter <= 0.0 ||
        !std::isfinite(targetVolumeCubicMeters) || targetVolumeCubicMeters <= 0.0) {
        return std::nullopt;
    }

    // At most one relaxation time's worth of steady flow is lost while accelerating from rest.
    const double steadyFlow = pressureHeadPascals / resistancePascalSecondsPerCubicMeter;
    double lowerTime = targetVolumeCubicMeters / steadyFlow;
    double upperTime = lowerTime + inertanceKilogramsPerMeterToTheFourth / resistancePascalSecondsPerCubicMeter;
    if (!std::isfinite(upperTime) || !std::isfinite(steadyFlow) || steadyFlow <= 0.0) {
        return std::nullopt;
    }
    for (double midpoint = std::midpoint(lowerTime, upperTime); midpoint > lowerTime && midpoint < upperTime;
         midpoint = std::midpoint(lowerTime, upperTime)) {
        const auto motion = evaluateHydraulicStartup(
            pressureHeadPascals, inertanceKilogramsPerMeterToTheFourth, resistancePascalSecondsPerCubicMeter, midpoint);
        if (!motion) {
            return std::nullopt;
        }
        if (motion->transportedVolumeCubicMeters < targetVolumeCubicMeters) {
            lowerTime = midpoint;
        } else {
            upperTime = midpoint;
        }
    }
    return upperTime;
}

} // namespace derivean::simulation::hydraulicStartup
