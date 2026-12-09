#include "hydraulic-startup/fn/EvaluateHydraulicStartup.hpp"

#include <cmath>

namespace derivean::simulation::hydraulicStartup {

namespace {

[[nodiscard]] double meanFlowFraction(double elapsedRelaxationTimes, double finalFlowFraction) noexcept {
    if (elapsedRelaxationTimes < 0.01) {
        // Time-average of the Taylor series of 1 - exp(-t / relaxationTime).
        const double age = elapsedRelaxationTimes;
        return age * (0.5 + age * (-1.0 / 6.0 + age * (1.0 / 24.0 + age * (-1.0 / 120.0 + age / 720.0))));
    }
    return 1.0 - finalFlowFraction / elapsedRelaxationTimes;
}

[[nodiscard]] double meanSquaredFlowFraction(double elapsedRelaxationTimes, double finalFlowFraction) noexcept {
    if (elapsedRelaxationTimes < 0.01) {
        // Time-average of the squared profile, evaluated without cancellation at release.
        const double age = elapsedRelaxationTimes;
        return age * age *
            (1.0 / 3.0 + age * (-0.25 + age * (7.0 / 60.0 + age * (-1.0 / 24.0 + age * (31.0 / 2520.0 - age / 320.0)))));
    }
    return 1.0 - (finalFlowFraction * (1.0 + 0.5 * finalFlowFraction)) / elapsedRelaxationTimes;
}

} // namespace

std::optional<HydraulicStartupReadings> evaluateHydraulicStartup(
    double pressureHeadPascals, double inertanceKilogramsPerMeterToTheFourth,
    double resistancePascalSecondsPerCubicMeter, double elapsedSeconds
) noexcept {
    if (!std::isfinite(pressureHeadPascals) || !std::isfinite(elapsedSeconds) || elapsedSeconds < 0.0 ||
        !std::isfinite(inertanceKilogramsPerMeterToTheFourth) || inertanceKilogramsPerMeterToTheFourth <= 0.0 ||
        !std::isfinite(resistancePascalSecondsPerCubicMeter) || resistancePascalSecondsPerCubicMeter <= 0.0) {
        return std::nullopt;
    }
    if (elapsedSeconds == 0.0 || pressureHeadPascals == 0.0) {
        return HydraulicStartupReadings{};
    }
    const double relaxationSeconds = inertanceKilogramsPerMeterToTheFourth / resistancePascalSecondsPerCubicMeter;
    const double steadyFlow = pressureHeadPascals / resistancePascalSecondsPerCubicMeter;
    if (!std::isfinite(relaxationSeconds) || relaxationSeconds <= 0.0 || !std::isfinite(steadyFlow)) {
        return std::nullopt;
    }
    const double elapsedRelaxationTimes = elapsedSeconds / relaxationSeconds;
    const double finalFlowFraction = -std::expm1(-elapsedRelaxationTimes);
    const double flow = steadyFlow * finalFlowFraction;
    const double transportedVolume = (steadyFlow * meanFlowFraction(elapsedRelaxationTimes, finalFlowFraction)) * elapsedSeconds;
    const double kineticEnergy = 0.5 * (inertanceKilogramsPerMeterToTheFourth * flow) * flow;
    const double heat = (pressureHeadPascals * (steadyFlow * meanSquaredFlowFraction(elapsedRelaxationTimes, finalFlowFraction))) *
        elapsedSeconds;
    if (!std::isfinite(transportedVolume) || !std::isfinite(kineticEnergy) || !std::isfinite(heat)) {
        return std::nullopt;
    }
    return HydraulicStartupReadings{flow, transportedVolume, kineticEnergy, heat};
}

} // namespace derivean::simulation::hydraulicStartup
