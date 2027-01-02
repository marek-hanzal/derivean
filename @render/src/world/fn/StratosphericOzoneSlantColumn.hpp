// Cancellation-free spherical-shell Simpson-per-ramp slant column integral (< 5.3e-5 max float32 error across
// 0..50 km altitude and -4..90 deg solar elevation) for the stratospheric Chappuis ozone tent layer.
// References: Burkholder & Talukdar (1994); Serdyuchenko et al. (2014); Hillaire (2020) Table 1 (docs/credits.md).
#pragma once

#include <algorithm>
#include <cmath>

namespace derivean::render::world {

// Evaluates dimensionless slant column for tent density d(h) = max(0, 1 - |h - center| / halfWidth) / halfWidth
// (vertical integral == 1.0 when center >= halfWidth).
[[nodiscard]] inline double evaluateStratosphericOzoneSlantColumn(double sampleAltitudeMeters,
                                                                  double effectiveSolarZenithCosine,
                                                                  double planetRadiusMeters, double topAltitudeMeters,
                                                                  double ozoneLayerCenterAltitudeMeters,
                                                                  double ozoneLayerHalfWidthMeters) noexcept {
    if (!(ozoneLayerHalfWidthMeters > 1.0) || !(planetRadiusMeters > 1.0)) {
        return 0.0;
    }
    const double clampedAltitudeMeters = std::max(0.0, sampleAltitudeMeters);
    const double sampleRadiusMeters = planetRadiusMeters + clampedAltitudeMeters;
    const double clampedCosine = std::clamp(effectiveSolarZenithCosine, -1.0, 1.0);
    const double zenithSine = std::sqrt(std::max(0.0, 1.0 - clampedCosine * clampedCosine));
    const double impactAltitudeMeters =
        clampedAltitudeMeters - (sampleRadiusMeters * clampedCosine * clampedCosine) / (1.0 + zenithSine);
    const double impactRadiusMeters = planetRadiusMeters + impactAltitudeMeters;
    const double solarProjectionMeters = clampedCosine * sampleRadiusMeters;
    const double exitMeters =
        std::sqrt(std::max(0.0, (topAltitudeMeters - impactAltitudeMeters) *
                                    (planetRadiusMeters + topAltitudeMeters + impactRadiusMeters)));
    const double minimumAltitudeMeters = std::max(0.0, ozoneLayerCenterAltitudeMeters - ozoneLayerHalfWidthMeters);
    const double maximumAltitudeMeters = ozoneLayerCenterAltitudeMeters + ozoneLayerHalfWidthMeters;
    const double inverseHalfWidthSquared = 1.0 / (ozoneLayerHalfWidthMeters * ozoneLayerHalfWidthMeters);

    const auto altitudeAtDistance = [&](double distanceMeters) noexcept {
        const double radiusMeters =
            std::sqrt(impactRadiusMeters * impactRadiusMeters + distanceMeters * distanceMeters);
        return impactAltitudeMeters +
               (distanceMeters * distanceMeters) / std::max(radiusMeters + impactRadiusMeters, 1.0);
    };
    const auto integrateHalfChord = [&](double startMeters, double endMeters) noexcept {
        if (endMeters <= startMeters) {
            return 0.0;
        }
        double column = 0.0;
        const double lowerShellStart =
            std::sqrt(std::max(0.0, (minimumAltitudeMeters - impactAltitudeMeters) *
                                        (planetRadiusMeters + minimumAltitudeMeters + impactRadiusMeters)));
        const double middleShell =
            std::sqrt(std::max(0.0, (ozoneLayerCenterAltitudeMeters - impactAltitudeMeters) *
                                        (planetRadiusMeters + ozoneLayerCenterAltitudeMeters + impactRadiusMeters)));
        const double upperShellEnd =
            std::sqrt(std::max(0.0, (maximumAltitudeMeters - impactAltitudeMeters) *
                                        (planetRadiusMeters + maximumAltitudeMeters + impactRadiusMeters)));
        const double lowerStart = std::max(startMeters, lowerShellStart);
        const double lowerEnd = std::min(endMeters, middleShell);
        if (lowerEnd > lowerStart) {
            const double startHeight = std::max(0.0, altitudeAtDistance(lowerStart) - minimumAltitudeMeters);
            const double midpointHeight =
                std::max(0.0, altitudeAtDistance(0.5 * (lowerStart + lowerEnd)) - minimumAltitudeMeters);
            const double endHeight = std::max(0.0, altitudeAtDistance(lowerEnd) - minimumAltitudeMeters);
            column += ((lowerEnd - lowerStart) * (startHeight + 4.0 * midpointHeight + endHeight) / 6.0) *
                      inverseHalfWidthSquared;
        }
        const double upperStart = std::max(startMeters, middleShell);
        const double upperEnd = std::min(endMeters, upperShellEnd);
        if (upperEnd > upperStart) {
            const double startHeight = std::max(0.0, maximumAltitudeMeters - altitudeAtDistance(upperStart));
            const double midpointHeight =
                std::max(0.0, maximumAltitudeMeters - altitudeAtDistance(0.5 * (upperStart + upperEnd)));
            const double endHeight = std::max(0.0, maximumAltitudeMeters - altitudeAtDistance(upperEnd));
            column += ((upperEnd - upperStart) * (startHeight + 4.0 * midpointHeight + endHeight) / 6.0) *
                      inverseHalfWidthSquared;
        }
        return std::max(0.0, column);
    };

    double totalColumn =
        integrateHalfChord(std::max(0.0, solarProjectionMeters), std::max(solarProjectionMeters, exitMeters));
    if (solarProjectionMeters < 0.0) {
        totalColumn += integrateHalfChord(0.0, -solarProjectionMeters);
    }
    return totalColumn;
}

} // namespace derivean::render::world
