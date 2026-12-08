#pragma once

#include <cmath>
#include <optional>

namespace derivean::simulation::hydrostaticHead {

// Equal surface pressures and constant density. A higher inlet gives a positive pressure drop.
[[nodiscard]] inline std::optional<double> computeHydrostaticHeadPressurePascals(
    double densityKilogramsPerCubicMeter, double gravityMetersPerSecondSquared, double inletMinusOutletHeightMeters
) noexcept {
    if (!std::isfinite(densityKilogramsPerCubicMeter) || densityKilogramsPerCubicMeter <= 0.0 ||
        !std::isfinite(gravityMetersPerSecondSquared) || gravityMetersPerSecondSquared < 0.0 ||
        !std::isfinite(inletMinusOutletHeightMeters)) {
        return std::nullopt;
    }
    const double pressure = densityKilogramsPerCubicMeter * gravityMetersPerSecondSquared * inletMinusOutletHeightMeters;
    return std::isfinite(pressure) ? std::optional{pressure} : std::nullopt;
}

} // namespace derivean::simulation::hydrostaticHead
