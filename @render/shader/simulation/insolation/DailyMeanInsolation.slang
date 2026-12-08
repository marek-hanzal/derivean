#pragma once

#include "simulation/insolation/SolarAngles.slang"

// 4-point Gauss-Legendre quadrature nodes and weights on [-1, +1] (Abramowitz & Stegun 1964, Table 25.4).
static const float kGaussLegendreNodeInner = 0.33998104358485626480;

static const float kGaussLegendreNodeOuter = 0.86113631159405257522;

static const float kGaussLegendreWeightInner = 0.65214515486254614263;

static const float kGaussLegendreWeightOuter = 0.34785484513745385737;

// #163 calibrates normalized absorbed dose against independent zenith samples. See docs/architecture.md.
// Four daily-mean samples per smooth segment keep the high-tilt solstice error within 5e-5 at pi / 3.
static const float kMaximumDeclinationPanelRadians = 1.04719755119659774615; // pi / 3

// Exact Milankovitch daily-mean cosine of solar zenith angle at (latitudeSine, latitudeCosine, sineDeclination) (Berger 1978).
float computeDailyMeanCosineZenithAtDeclinationGpu(
    float latitudeSine,
    float latitudeCosine,
    float sineDeclination
) {
    const float clampedSineDeclination = clamp(sineDeclination, -1.0, 1.0);
    const float cosineDeclination = sqrt(max(0.0, 1.0 - clampedSineDeclination * clampedSineDeclination));
    const float sineProduct = latitudeSine * clampedSineDeclination;
    const float cosineProduct = latitudeCosine * cosineDeclination;
    if (cosineProduct <= 1.0e-6) {
        return max(0.0, sineProduct);
    }
    if (-sineProduct >= cosineProduct) {
        // Exact polar night: return 0.0 before acos(1.0) so Metal fast-math cannot inject positive noise (#109).
        return 0.0;
    }
    if (-sineProduct <= -cosineProduct) {
        // Exact polar day: sunset hour angle is pi, sin(pi) = 0, daily mean = latitudeSine * sineDeclination.
        return max(0.0, sineProduct);
    }
    const float sunsetHourAngleCosine = clamp(-sineProduct / cosineProduct, -1.0, 1.0);
    const float sunsetHourAngleRadians = acos(sunsetHourAngleCosine);
    // Exact algebraic sin(acos(c)) = sqrt((1 - c)(1 + c)) avoids D3D12 hardware sin SFU error (<= 0.0008, #133).
    const float sunsetHourAngleSine =
        sqrt(max(0.0, (1.0 - sunsetHourAngleCosine) * (1.0 + sunsetHourAngleCosine)));
    const float dailyMeanCosineZenith =
        (sineProduct * sunsetHourAngleRadians + cosineProduct * sunsetHourAngleSine) / kPi;
    return max(0.0, dailyMeanCosineZenith);
}

// 4-point Gauss-Legendre integral of daily-mean cosine zenith over a smooth orbital-longitude sub-interval
// free of polar-day/polar-night kinks (Abramowitz & Stegun 1964, Table 25.4; Berger 1978; NOAA).
float integrateSmoothDailyMeanCosineZenithPanelGpu(
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float subIntervalStartLongitudeRadians,
    float subIntervalEndLongitudeRadians
) {
    const float halfWidthRadians = 0.5 * (subIntervalEndLongitudeRadians - subIntervalStartLongitudeRadians);
    if (halfWidthRadians <= 0.0) {
        return 0.0;
    }
    const float midpointLongitudeRadians = 0.5 * (subIntervalStartLongitudeRadians + subIntervalEndLongitudeRadians);
    const float innerOffset = halfWidthRadians * kGaussLegendreNodeInner;
    const float outerOffset = halfWidthRadians * kGaussLegendreNodeOuter;
    const float innerSum =
        computeDailyMeanCosineZenithAtDeclinationGpu(
            latitudeSine, latitudeCosine, sineAxialObliquity * sin(midpointLongitudeRadians - innerOffset)
        ) +
        computeDailyMeanCosineZenithAtDeclinationGpu(
            latitudeSine, latitudeCosine, sineAxialObliquity * sin(midpointLongitudeRadians + innerOffset)
        );
    const float outerSum =
        computeDailyMeanCosineZenithAtDeclinationGpu(
            latitudeSine, latitudeCosine, sineAxialObliquity * sin(midpointLongitudeRadians - outerOffset)
        ) +
        computeDailyMeanCosineZenithAtDeclinationGpu(
            latitudeSine, latitudeCosine, sineAxialObliquity * sin(midpointLongitudeRadians + outerOffset)
        );
    return halfWidthRadians * (kGaussLegendreWeightInner * innerSum + kGaussLegendreWeightOuter * outerSum);
}

// Finds up to 2 exact polar-day / polar-night transition longitudes (lambda == +/-criticalAngle mod pi)
// strictly inside a panel of width < pi.
void findPolarTransitionRootsInPanelGpu(
    float panelStartLongitudeRadians,
    float panelEndLongitudeRadians,
    bool hasPolarTransitions,
    float criticalTransitionAngleRadians,
    out float outFirstSplitLongitudeRadians,
    out float outSecondSplitLongitudeRadians,
    out int outSplitCount
) {
    outSplitCount = 0;
    outFirstSplitLongitudeRadians = panelEndLongitudeRadians;
    outSecondSplitLongitudeRadians = panelEndLongitudeRadians;
    if (!hasPolarTransitions) {
        return;
    }
    const float panelWidthRadians = panelEndLongitudeRadians - panelStartLongitudeRadians;
    const float boundaryMarginRadians = 1.0e-5 * panelWidthRadians;
    const float firstCandidate =
        criticalTransitionAngleRadians +
        kPi * floor((panelStartLongitudeRadians - criticalTransitionAngleRadians) / kPi + 1.0);
    if (firstCandidate > panelStartLongitudeRadians + boundaryMarginRadians &&
        firstCandidate < panelEndLongitudeRadians - boundaryMarginRadians) {
        outFirstSplitLongitudeRadians = firstCandidate;
        outSplitCount = 1;
    }
    if (criticalTransitionAngleRadians > 1.0e-5) {
        const float secondCandidate =
            -criticalTransitionAngleRadians +
            kPi * floor((panelStartLongitudeRadians + criticalTransitionAngleRadians) / kPi + 1.0);
        if (secondCandidate > panelStartLongitudeRadians + boundaryMarginRadians &&
            secondCandidate < panelEndLongitudeRadians - boundaryMarginRadians) {
            if (outSplitCount == 0) {
                outFirstSplitLongitudeRadians = secondCandidate;
                outSplitCount = 1;
            } else if (abs(secondCandidate - outFirstSplitLongitudeRadians) > boundaryMarginRadians) {
                if (secondCandidate < outFirstSplitLongitudeRadians) {
                    outSecondSplitLongitudeRadians = outFirstSplitLongitudeRadians;
                    outFirstSplitLongitudeRadians = secondCandidate;
                } else {
                    outSecondSplitLongitudeRadians = secondCandidate;
                }
                outSplitCount = 2;
            }
        }
    }
}

float integrateDailyMeanCosineZenithOverBoundedSpanGpu(
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    bool hasPolarTransitions,
    float criticalTransitionAngleRadians,
    float spanStartLongitudeRadians,
    float spanEndLongitudeRadians
) {
    const float spanWidthRadians = spanEndLongitudeRadians - spanStartLongitudeRadians;
    if (spanWidthRadians <= 0.0) {
        return 0.0;
    }
    const int panelCount = max(1, int(ceil(spanWidthRadians / kMaximumDeclinationPanelRadians)));
    const float panelStepRadians = spanWidthRadians / float(panelCount);
    float integralSum = 0.0;
    for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
        const float panelStart = spanStartLongitudeRadians + float(panelIndex) * panelStepRadians;
        const float panelEnd = (panelIndex + 1 == panelCount) ? spanEndLongitudeRadians : (panelStart + panelStepRadians);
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
            integralSum += integrateSmoothDailyMeanCosineZenithPanelGpu(
                latitudeSine, latitudeCosine, sineAxialObliquity, segmentStartLongitudeRadians, segmentEndLongitudeRadians
            );
            segmentStartLongitudeRadians = segmentEndLongitudeRadians;
        }
    }
    return integralSum;
}

float integrateDailyMeanCosineZenithOverLongitudeIntervalGpu(
    float latitudeSine,
    float latitudeCosine,
    float sineAxialObliquity,
    float startLongitudeRadians,
    float endLongitudeRadians
) {
    const float totalSpanRadians = endLongitudeRadians - startLongitudeRadians;
    if (totalSpanRadians <= 0.0) {
        return 0.0;
    }
    const float absoluteSineObliquity = abs(sineAxialObliquity);
    const bool hasPolarTransitions =
        (absoluteSineObliquity > 1.0e-6) && (latitudeCosine < absoluteSineObliquity);
    const float criticalTransitionAngleRadians = hasPolarTransitions
        ? asin(clamp(latitudeCosine / absoluteSineObliquity, 0.0, 1.0))
        : 0.0;

    // Single call-site loop over 1 pass (normal <= 2*pi span) or 2 passes (multi-orbit full + remainder)
    // avoids duplicating inlined quadrature code across Metal/DXIL backends.
    const bool exceedsSingleOrbit = (totalSpanRadians > kTwoPi);
    const float fullOrbitCount = exceedsSingleOrbit ? floor(totalSpanRadians / kTwoPi) : 0.0;
    const float remainderSpanRadians = exceedsSingleOrbit ? (totalSpanRadians - fullOrbitCount * kTwoPi) : totalSpanRadians;
    const int passCount = exceedsSingleOrbit ? ((remainderSpanRadians > 1.0e-6) ? 2 : 1) : 1;
    float accumulatedIntegral = 0.0;
    for (int passIndex = 0; passIndex < passCount; ++passIndex) {
        const bool isFullOrbitPass = (exceedsSingleOrbit && passIndex == 0);
        // Symmetry sin(pi - lambda) == sin(lambda) gives integral over [0, 2*pi] == 2 * integral over [-pi/2, +pi/2].
        const float passStart = isFullOrbitPass ? (-0.5 * kPi) : startLongitudeRadians;
        const float passEnd = isFullOrbitPass ? (0.5 * kPi) : (startLongitudeRadians + remainderSpanRadians);
        const float passWeight = isFullOrbitPass ? (2.0 * fullOrbitCount) : 1.0;
        accumulatedIntegral += passWeight * integrateDailyMeanCosineZenithOverBoundedSpanGpu(
            latitudeSine,
            latitudeCosine,
            sineAxialObliquity,
            hasPolarTransitions,
            criticalTransitionAngleRadians,
            passStart,
            passEnd
        );
    }
    return accumulatedIntegral / totalSpanRadians;
}
