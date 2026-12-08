#pragma once

#include "simulation/math/AccurateSinc.slang"
#include "simulation/insolation/DailyMeanInsolation.slang"
#include "simulation/insolation/MultiOrbitRemainderInsolation.slang"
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

    const float sunsetHourAngleRadians = computeSunsetHourAngleGpu(sineProduct, cosineProduct);
    if (sunsetHourAngleRadians <= 0.0) {
        return 0.0;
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
    float pieceStartFraction,
    float pieceEndFraction,
    float pieceStartLongitudeRadians,
    float pieceEndLongitudeRadians
) {
    const float segmentStartHourAngleRadians = startHourAngleRadians + pieceStartFraction * remainderDeltaHourAngleRadians;
    const float segmentDeltaHourAngleRadians = (pieceEndFraction - pieceStartFraction) * remainderDeltaHourAngleRadians;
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

float integrateSunlitRemainderArcWithinOneOrbitGpu(
    float startHourAngleRadians,
    float remainderDeltaHourAngleRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float remainderStartLongitudeRadians,
    float remainderLongitudeSpan
) {
    if (remainderDeltaHourAngleRadians <= 0.0) {
        return 0.0;
    }
    const float remainderEndLongitudeRadians = remainderStartLongitudeRadians + remainderLongitudeSpan;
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
    float integralSum = 0.0;
    // Fractions tile the entire hour-angle sweep even when absolute longitudes round to the same float.
    float panelStartFraction = 0.0;
    for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
        const float panelEndFraction = (panelIndex + 1 == panelCount)
            ? 1.0 : float(panelIndex + 1) / float(panelCount);
        const float panelStart = remainderStartLongitudeRadians + panelStartFraction * remainderLongitudeSpan;
        const float panelEnd = remainderStartLongitudeRadians + panelEndFraction * remainderLongitudeSpan;
        float firstSplit = panelEnd;
        float secondSplit = panelEnd;
        int splitCount = 0;
        findPolarTransitionRootsInPanelGpu(
            panelStart, panelEnd, hasPolarTransitions, criticalTransitionAngleRadians, firstSplit, secondSplit, splitCount
        );
        float segmentStartLongitudeRadians = panelStart;
        float segmentStartFraction = panelStartFraction;
        const int segmentCount = splitCount + 1;
        for (int segmentIndex = 0; segmentIndex < segmentCount; ++segmentIndex) {
            const float segmentEndLongitudeRadians = (segmentIndex == 0)
                ? ((splitCount >= 1) ? firstSplit : panelEnd)
                : ((segmentIndex == 1 && splitCount == 2) ? secondSplit : panelEnd);
            const float segmentEndFraction = (segmentIndex + 1 == segmentCount) ? panelEndFraction : clamp(
                (segmentEndLongitudeRadians - remainderStartLongitudeRadians) / remainderLongitudeSpan,
                segmentStartFraction, panelEndFraction
            );
            integralSum += integrateSunlitRemainderSegmentPieceGpu(
                startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine,
                sineAxialObliquity, segmentStartFraction, segmentEndFraction,
                segmentStartLongitudeRadians, segmentEndLongitudeRadians
            );
            segmentStartLongitudeRadians = segmentEndLongitudeRadians;
            segmentStartFraction = segmentEndFraction;
        }
        panelStartFraction = panelEndFraction;
    }
    return integralSum;
}

float integrateSunlitRemainderArcWithEvolvingDeclinationGpu(
    float startHourAngleRadians,
    float remainderDeltaHourAngleRadians,
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float remainderStartLongitudeRadians,
    float remainderLongitudeSpanRadians
) {
    if (remainderDeltaHourAngleRadians <= 0.0) {
        return 0.0;
    }
    if (remainderLongitudeSpanRadians <= kTwoPi) {
        return integrateSunlitRemainderArcWithinOneOrbitGpu(
            startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine,
            sineAxialObliquity, remainderStartLongitudeRadians, remainderLongitudeSpanRadians
        );
    }

    // Complete orbits share orbital phase; only the leftover span needs its own polar splits.
    // Keep orbit counts in floating point. Only the single-orbit panel count is converted to int.
    const float tailLongitudeSpanRadians = clamp(fmod(remainderLongitudeSpanRadians, kTwoPi), 0.0, kTwoPi);
    const float fullOrbitCount = round((remainderLongitudeSpanRadians - tailLongitudeSpanRadians) / kTwoPi);
    const float tailHourAngleSweepRadians =
        remainderDeltaHourAngleRadians * (tailLongitudeSpanRadians / remainderLongitudeSpanRadians);
    const float completeOrbitHourAngleSweepRadians = remainderDeltaHourAngleRadians - tailHourAngleSweepRadians;
    const float meanCompleteOrbitProjection = averageCompleteOrbitsOfSolarRemainderGpu(
        startHourAngleRadians, completeOrbitHourAngleSweepRadians, latitudeSine, latitudeCosine,
        sineAxialObliquity, remainderStartLongitudeRadians, fullOrbitCount,
        int(ceil(kTwoPi / kMaximumRemainderPanelRadians))
    );
    const float tailIntegral = integrateSunlitRemainderArcWithinOneOrbitGpu(
        startHourAngleRadians + completeOrbitHourAngleSweepRadians, tailHourAngleSweepRadians, latitudeSine,
        latitudeCosine, sineAxialObliquity, remainderStartLongitudeRadians, tailLongitudeSpanRadians
    );
    return meanCompleteOrbitProjection * completeOrbitHourAngleSweepRadians + tailIntegral;
}
