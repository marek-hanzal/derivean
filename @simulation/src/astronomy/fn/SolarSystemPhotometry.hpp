#pragma once

#include "astronomy/constant/SolarSystemOrbitalElements.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>

namespace derivean::simulation::astronomy {

// Computes apparent Johnson V-band planetary visual magnitude using Mallama & Hilton (2018)
// phase-curve polynomials and Saturn ring-opening photometry (see docs/credits.md).
[[nodiscard]] inline double evaluatePlanetaryApparentVisualMagnitude(
    std::size_t planetIndex, double absoluteVisualMagnitude, double heliocentricDistanceAstronomicalUnits,
    double geocentricDistanceAstronomicalUnits, double phaseAngleRadians, double ringOpeningSine) noexcept {
    const double safeDistanceProduct =
        std::max(heliocentricDistanceAstronomicalUnits * geocentricDistanceAstronomicalUnits, 1.0e-12);
    const double distanceModulus = 5.0 * std::log10(safeDistanceProduct);
    const double phaseAngleDegrees = std::clamp(phaseAngleRadians * (180.0 / std::numbers::pi), 0.0, 180.0);

    double phaseCurveDeltaMagnitude = 0.0;
    if (planetIndex == mercuryPlanetIndex) {
        const double boundedPhase = std::min(phaseAngleDegrees, 170.0);
        phaseCurveDeltaMagnitude =
            boundedPhase *
            (6.3280e-2 +
             boundedPhase * (-1.6336e-3 +
                             boundedPhase * (3.3644e-5 +
                                             boundedPhase * (-3.4265e-7 +
                                                             boundedPhase * (1.6893e-9 - 3.0334e-12 * boundedPhase)))));
        if (phaseAngleDegrees > 170.0) {
            phaseCurveDeltaMagnitude += 0.25 * (phaseAngleDegrees - 170.0);
        }
    } else if (planetIndex == venusPlanetIndex) {
        const double boundedPhase = std::min(phaseAngleDegrees, 163.7);
        phaseCurveDeltaMagnitude =
            boundedPhase *
            (-1.044e-3 + boundedPhase * (3.687e-4 + boundedPhase * (-2.814e-6 + 8.938e-9 * boundedPhase)));
        if (phaseAngleDegrees > 163.7) {
            // Smooth forward-scattering tail transition past 163.7 degrees without discontinuity.
            phaseCurveDeltaMagnitude += 0.04 * (phaseAngleDegrees - 163.7);
        }
    } else if (planetIndex == marsPlanetIndex) {
        const double boundedPhase = std::min(phaseAngleDegrees, 50.0);
        phaseCurveDeltaMagnitude = boundedPhase * (2.267e-2 - 1.302e-4 * boundedPhase);
        if (phaseAngleDegrees > 50.0) {
            phaseCurveDeltaMagnitude += 0.020 * (phaseAngleDegrees - 50.0);
        }
    } else if (planetIndex == jupiterPlanetIndex) {
        const double boundedPhase = std::min(phaseAngleDegrees, 12.0);
        phaseCurveDeltaMagnitude = boundedPhase * (-3.7e-4 + 6.16e-4 * boundedPhase);
    } else if (planetIndex == saturnPlanetIndex) {
        const double boundedPhase = std::min(phaseAngleDegrees, 6.5);
        const double clampedRingSine = std::clamp(ringOpeningSine, 0.0, 1.0);
        phaseCurveDeltaMagnitude =
            -1.825 * clampedRingSine + 0.026 * boundedPhase - 0.378 * clampedRingSine * std::exp(-2.25 * boundedPhase);
    } else if (planetIndex == uranusPlanetIndex) {
        phaseCurveDeltaMagnitude = 0.0028 * std::min(phaseAngleDegrees, 3.5);
    } else if (planetIndex == neptunePlanetIndex) {
        phaseCurveDeltaMagnitude = 0.0020 * std::min(phaseAngleDegrees, 2.0);
    }

    return absoluteVisualMagnitude + distanceModulus + phaseCurveDeltaMagnitude;
}

} // namespace derivean::simulation::astronomy
