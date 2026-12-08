#pragma once

#include "simulation/math/AccurateSinc.slang"
#include "simulation/insolation/DailyMeanInsolation.slang"
#include "simulation/insolation/SolarAngles.slang"

// A 0.05 rad midpoint-declination segment stays within 1.5e-3 in the measured polar remainder cases.
static const float kMaximumRemainderPanelRadians = 0.05;

// Integrates max(0, sinLat*sinDec + cosLat*cosDec*cos(h)) over [hourAngleStart, hourAngleStart + deltaHourAngle]
// while preserving short FP32 arc spans (e.g. 60 Hz live steps where deltaHourAngle ~ 1.2e-6 rad) without
// forming (hourAngleStart + deltaHourAngle) - hourAngleStart cancellation (#80) or SFU sin(x)/x bias (#128).
float integrateSunlitArcSpanGpu(
    float hourAngleStartRadians,
    float deltaHourAngleRadians,
    float sineLatitudeSineDeclination,
    float cosineLatitudeCosineDeclination,
    float sunsetHourAngleRadians
) {
    if (deltaHourAngleRadians <= 0.0 || hourAngleStartRadians >= sunsetHourAngleRadians) {
        return 0.0;
    }
    const float trimStartRadians = max(0.0, -sunsetHourAngleRadians - hourAngleStartRadians);
    if (trimStartRadians >= deltaHourAngleRadians) {
        return 0.0;
    }
    const float maximumSpanBeforeSunset = max(0.0, sunsetHourAngleRadians - hourAngleStartRadians);
    const float sunlitSpanRadians = min(deltaHourAngleRadians, maximumSpanBeforeSunset) - trimStartRadians;
    if (sunlitSpanRadians <= 0.0) {
        return 0.0;
    }
    const float clippedStartRadians =
        (hourAngleStartRadians < -sunsetHourAngleRadians) ? (-sunsetHourAngleRadians) : hourAngleStartRadians;
    const float halfSunlitSpanRadians = 0.5 * sunlitSpanRadians;
    const float midpointRadians = clippedStartRadians + halfSunlitSpanRadians;
    const float sineDifference =
        sunlitSpanRadians * cos(midpointRadians) * computeAccurateSincGpu(halfSunlitSpanRadians);
    return sineLatitudeSineDeclination * sunlitSpanRadians + cosineLatitudeCosineDeclination * sineDifference;
}

float integrateSunlitRemainderArcAtDeclinationGpu(
    float startHourAngleRadians,
    float deltaHourAngleRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineDeclination
) {
    if (deltaHourAngleRadians <= 0.0) {
        return 0.0;
    }
    const float clampedSineDeclination = clamp(sineDeclination, -1.0, 1.0);
    const float cosineDeclination = sqrt(max(0.0, 1.0 - clampedSineDeclination * clampedSineDeclination));
    const float sineProduct = latitudeSine * clampedSineDeclination;
    const float cosineProduct = latitudeCosine * cosineDeclination;

    float sunsetHourAngleRadians = 0.0;
    if (cosineProduct <= 1.0e-6) {
        if (sineProduct <= 0.0) {
            return 0.0;
        }
        sunsetHourAngleRadians = kPi;
    } else if (-sineProduct >= cosineProduct) {
        return 0.0;
    } else if (-sineProduct <= -cosineProduct) {
        sunsetHourAngleRadians = kPi;
    } else {
        sunsetHourAngleRadians = acos(clamp(-sineProduct / cosineProduct, -1.0, 1.0));
    }

    const float wrappedStartHourAngle = wrapAngleMinusPiPiGpu(startHourAngleRadians);
    const float distanceToPi = max(0.0, kPi - wrappedStartHourAngle);
    if (deltaHourAngleRadians <= distanceToPi) {
        return integrateSunlitArcSpanGpu(
            wrappedStartHourAngle, deltaHourAngleRadians, sineProduct, cosineProduct, sunsetHourAngleRadians
        );
    }
    return integrateSunlitArcSpanGpu(
               wrappedStartHourAngle, distanceToPi, sineProduct, cosineProduct, sunsetHourAngleRadians
           ) +
           integrateSunlitArcSpanGpu(
               -kPi, deltaHourAngleRadians - distanceToPi, sineProduct, cosineProduct, sunsetHourAngleRadians
           );
}

float integrateSunlitRemainderSegmentPieceGpu(
    float startHourAngleRadians,
    float remainderDeltaHourAngleRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float remainderStartLongitudeRadians,
    float remainderLongitudeSpanRadians,
    float pieceStartLongitudeRadians,
    float pieceEndLongitudeRadians
) {
    const float fractionStart = (pieceStartLongitudeRadians - remainderStartLongitudeRadians) / remainderLongitudeSpanRadians;
    const float fractionEnd = (pieceEndLongitudeRadians - remainderStartLongitudeRadians) / remainderLongitudeSpanRadians;
    const float segmentStartHourAngleRadians = startHourAngleRadians + fractionStart * remainderDeltaHourAngleRadians;
    const float segmentDeltaHourAngleRadians = (fractionEnd - fractionStart) * remainderDeltaHourAngleRadians;
    const float segmentMidpointSineDeclination =
        sineAxialObliquity * sin(0.5 * (pieceStartLongitudeRadians + pieceEndLongitudeRadians));
    return integrateSunlitRemainderArcAtDeclinationGpu(
        segmentStartHourAngleRadians,
        segmentDeltaHourAngleRadians,
        latitudeSine,
        latitudeCosine,
        segmentMidpointSineDeclination
    );
}

float integrateSunlitRemainderArcWithEvolvingDeclinationGpu(
    float startHourAngleRadians,
    float remainderDeltaHourAngleRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float remainderStartLongitudeRadians,
    float remainderEndLongitudeRadians
) {
    if (remainderDeltaHourAngleRadians <= 0.0) {
        return 0.0;
    }
    const float remainderLongitudeSpan = remainderEndLongitudeRadians - remainderStartLongitudeRadians;
    if (remainderLongitudeSpan <= 1.0e-6 || abs(remainderLongitudeSpan * sineAxialObliquity) <= 1.0e-6) {
        const float midpointSineDeclination =
            sineAxialObliquity * sin(0.5 * (remainderStartLongitudeRadians + remainderEndLongitudeRadians));
        return integrateSunlitRemainderArcAtDeclinationGpu(
            startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine, midpointSineDeclination
        );
    }

    const float absoluteSineObliquity = abs(sineAxialObliquity);
    const bool hasPolarTransitions =
        (absoluteSineObliquity > 1.0e-6) && (latitudeCosine < absoluteSineObliquity);
    const float criticalTransitionAngleRadians = hasPolarTransitions
        ? asin(clamp(latitudeCosine / absoluteSineObliquity, 0.0, 1.0))
        : 0.0;

    const int panelCount = max(1, int(ceil(remainderLongitudeSpan / kMaximumRemainderPanelRadians)));
    const float panelStepRadians = remainderLongitudeSpan / float(panelCount);
    float integralSum = 0.0;
    for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
        const float panelStart = remainderStartLongitudeRadians + float(panelIndex) * panelStepRadians;
        const float panelEnd =
            (panelIndex + 1 == panelCount) ? remainderEndLongitudeRadians : (panelStart + panelStepRadians);
        float firstSplit = panelEnd;
        float secondSplit = panelEnd;
        int splitCount = 0;
        findPolarTransitionRootsInPanelGpu(
            panelStart, panelEnd, hasPolarTransitions, criticalTransitionAngleRadians, firstSplit, secondSplit, splitCount
        );
        float segmentStartLongitudeRadians = panelStart;
        const int segmentCount = splitCount + 1;
        for (int segmentIndex = 0; segmentIndex < segmentCount; ++segmentIndex) {
            const float segmentEndLongitudeRadians = (segmentIndex == 0)
                ? ((splitCount >= 1) ? firstSplit : panelEnd)
                : ((segmentIndex == 1 && splitCount == 2) ? secondSplit : panelEnd);
            integralSum += integrateSunlitRemainderSegmentPieceGpu(
                startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine,
                sineAxialObliquity, remainderStartLongitudeRadians, remainderLongitudeSpan,
                segmentStartLongitudeRadians, segmentEndLongitudeRadians
            );
            segmentStartLongitudeRadians = segmentEndLongitudeRadians;
        }
    }
    return integralSum;
}
