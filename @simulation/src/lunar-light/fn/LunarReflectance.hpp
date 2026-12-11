#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

// NASA Lunar Fact Sheet geometric albedo at full phase. Applied as a gray
// reflectance scale to the solar irradiance model (see credits).
inline constexpr double lunarGeometricAlbedo = 0.12;

[[nodiscard]] inline double computeLunarScatteringPhaseFactor(double phaseAngleRadians) noexcept {
    if (!std::isfinite(phaseAngleRadians) || phaseAngleRadians <= 0.0) {
        return 1.0;
    }

    // The scattering factor inferred from Krisciunas and Schaefer's disk phase
    // law bottoms out near 155 degrees. Hold it there for thinner crescents
    // so the shrinking illuminated region sets the approach to new Moon.
    constexpr double radiansPerDegree = std::numbers::pi / 180.0;
    constexpr double maximumCalibratedAngleDegrees = 155.0;
    const double phaseDegrees = std::min(phaseAngleRadians / radiansPerDegree, maximumCalibratedAngleDegrees);
    const double halfAngle = phaseDegrees * radiansPerDegree / 2.0;
    const double phaseDegreesSquared = phaseDegrees * phaseDegrees;
    const double magnitudeChange = 0.026 * phaseDegrees + 4.0e-9 * phaseDegreesSquared * phaseDegreesSquared;
    const double measuredDiskPhase = std::pow(10.0, -0.4 * magnitudeChange);
    // Disk integral for a distant observer of a Lommel–Seeliger sphere,
    // normalized to full Moon (Muinonen and Lumme, see credits).
    const double uncalibratedDiskPhase =
        1.0 + std::sin(halfAngle) * std::tan(halfAngle) * std::log(std::tan(halfAngle / 2.0));
    return measuredDiskPhase / uncalibratedDiskPhase;
}

} // namespace derivean::simulation::astronomy
