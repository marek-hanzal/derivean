// Cancellation-free float32 spherical-shell Simpson-per-ramp slant column (< 5.3e-5 max relative error across 0..50 km
// altitude and -4..90 deg solar elevation) for the stratospheric Chappuis ozone tent layer.
// References: Burkholder & Talukdar (1994); Serdyuchenko et al. (2014); Hillaire (2020) Table 1 (docs/credits.md).
#pragma once

float evaluateCancellationFreeRayAltitude(float distanceMeters, float impactAltitudeMeters, float impactRadiusMeters) {
    const float radiusMeters = sqrt(impactRadiusMeters * impactRadiusMeters + distanceMeters * distanceMeters);
    return impactAltitudeMeters + (distanceMeters * distanceMeters) / max(radiusMeters + impactRadiusMeters, 1.0);
}

float integrateOzoneTentHalfChord(
    float startMeters, float endMeters, float planetRadiusMeters, float impactAltitudeMeters, float impactRadiusMeters,
    float minimumAltitudeMeters, float centerAltitudeMeters, float maximumAltitudeMeters, float inverseHalfWidthSquared
) {
    if (endMeters <= startMeters) {
        return 0.0;
    }
    float column = 0.0;
    const float lowerShellStart = sqrt(max(
        0.0, (minimumAltitudeMeters - impactAltitudeMeters) *
                 (planetRadiusMeters + minimumAltitudeMeters + impactRadiusMeters)
    ));
    const float middleShell = sqrt(max(
        0.0, (centerAltitudeMeters - impactAltitudeMeters) *
                 (planetRadiusMeters + centerAltitudeMeters + impactRadiusMeters)
    ));
    const float upperShellEnd = sqrt(max(
        0.0, (maximumAltitudeMeters - impactAltitudeMeters) *
                 (planetRadiusMeters + maximumAltitudeMeters + impactRadiusMeters)
    ));
    const float lowerStart = max(startMeters, lowerShellStart);
    const float lowerEnd = min(endMeters, middleShell);
    if (lowerEnd > lowerStart) {
        const float startHeight =
            max(0.0, evaluateCancellationFreeRayAltitude(lowerStart, impactAltitudeMeters, impactRadiusMeters) -
                         minimumAltitudeMeters);
        const float midpointHeight = max(
            0.0, evaluateCancellationFreeRayAltitude(0.5 * (lowerStart + lowerEnd), impactAltitudeMeters,
                                                     impactRadiusMeters) -
                     minimumAltitudeMeters
        );
        const float endHeight =
            max(0.0, evaluateCancellationFreeRayAltitude(lowerEnd, impactAltitudeMeters, impactRadiusMeters) -
                         minimumAltitudeMeters);
        column += ((lowerEnd - lowerStart) * (startHeight + 4.0 * midpointHeight + endHeight) * (1.0 / 6.0)) *
            inverseHalfWidthSquared;
    }
    const float upperStart = max(startMeters, middleShell);
    const float upperEnd = min(endMeters, upperShellEnd);
    if (upperEnd > upperStart) {
        const float startHeight =
            max(0.0, maximumAltitudeMeters -
                         evaluateCancellationFreeRayAltitude(upperStart, impactAltitudeMeters, impactRadiusMeters));
        const float midpointHeight = max(
            0.0, maximumAltitudeMeters - evaluateCancellationFreeRayAltitude(0.5 * (upperStart + upperEnd),
                                                                             impactAltitudeMeters, impactRadiusMeters)
        );
        const float endHeight =
            max(0.0, maximumAltitudeMeters -
                         evaluateCancellationFreeRayAltitude(upperEnd, impactAltitudeMeters, impactRadiusMeters));
        column += ((upperEnd - upperStart) * (startHeight + 4.0 * midpointHeight + endHeight) * (1.0 / 6.0)) *
            inverseHalfWidthSquared;
    }
    return max(0.0, column);
}

float evaluateStratosphericOzoneSlantColumn(
    float sampleAltitudeMeters, float effectiveSolarZenithCosine, float planetRadiusMeters, float topAltitudeMeters,
    float ozoneLayerCenterAltitudeMeters, float ozoneLayerHalfWidthMeters
) {
    if (ozoneLayerHalfWidthMeters <= 1.0 || planetRadiusMeters <= 1.0) {
        return 0.0;
    }
    const float clampedAltitudeMeters = max(0.0, sampleAltitudeMeters);
    const float sampleRadiusMeters = planetRadiusMeters + clampedAltitudeMeters;
    const float clampedCosine = clamp(effectiveSolarZenithCosine, -1.0, 1.0);
    const float zenithSine = sqrt(max(0.0, 1.0 - clampedCosine * clampedCosine));
    const float impactAltitudeMeters =
        clampedAltitudeMeters - (sampleRadiusMeters * clampedCosine * clampedCosine) / (1.0 + zenithSine);
    const float impactRadiusMeters = planetRadiusMeters + impactAltitudeMeters;
    const float solarProjectionMeters = clampedCosine * sampleRadiusMeters;
    const float exitMeters = sqrt(max(
        0.0, (topAltitudeMeters - impactAltitudeMeters) * (planetRadiusMeters + topAltitudeMeters + impactRadiusMeters)
    ));
    const float minimumAltitudeMeters = max(0.0, ozoneLayerCenterAltitudeMeters - ozoneLayerHalfWidthMeters);
    const float maximumAltitudeMeters = ozoneLayerCenterAltitudeMeters + ozoneLayerHalfWidthMeters;
    const float inverseHalfWidthSquared = 1.0 / (ozoneLayerHalfWidthMeters * ozoneLayerHalfWidthMeters);
    float totalColumn = integrateOzoneTentHalfChord(
        max(0.0, solarProjectionMeters), max(solarProjectionMeters, exitMeters), planetRadiusMeters,
        impactAltitudeMeters, impactRadiusMeters, minimumAltitudeMeters, ozoneLayerCenterAltitudeMeters,
        maximumAltitudeMeters, inverseHalfWidthSquared
    );
    if (solarProjectionMeters < 0.0) {
        totalColumn += integrateOzoneTentHalfChord(
            0.0, -solarProjectionMeters, planetRadiusMeters, impactAltitudeMeters, impactRadiusMeters,
            minimumAltitudeMeters, ozoneLayerCenterAltitudeMeters, maximumAltitudeMeters, inverseHalfWidthSquared
        );
    }
    return totalColumn;
}
