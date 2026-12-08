#pragma once

#include "droplet-settling/schema/SettlingLaw.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::dropletSettling {

// Godunov flux for the single-peaked hindered-settling law C (1 - C)^exponent.
// A positive result moves dispersed volume inward. Carrier volume has the opposite flux.
[[nodiscard]] inline double computeInwardSettlingFluxMetersPerSecond(
    double outerVolumeFraction,
    double innerVolumeFraction,
    const SettlingLaw& law
) noexcept {
    const bool sinks = law.inwardTerminalSpeedMetersPerSecond >= 0.0;
    const double upstream = sinks ? outerVolumeFraction : innerVolumeFraction;
    const double downstream = sinks ? innerVolumeFraction : outerVolumeFraction;
    const double peakFraction = 1.0 / (1.0 + law.hindranceExponent);
    const auto capacity = [&](double fraction) {
        return fraction * std::pow(1.0 - fraction, law.hindranceExponent);
    };
    return law.inwardTerminalSpeedMetersPerSecond *
        std::min(capacity(std::min(upstream, peakFraction)), capacity(std::max(downstream, peakFraction)));
}

} // namespace derivean::simulation::dropletSettling
