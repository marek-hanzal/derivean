#pragma once
// Cohesive GPU continuous phase-aware evolving-declination solar arc (Berger 1978; NOAA; Abramowitz & Stegun 1964), small-angle sinc accuracy (#128), cancellation-free radiative balance (#109), 3-regime phase-coupled albedo/emissivity balance (Budyko 1969; #118), and 48-bit budget helpers (1109 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

static const float kPi = 3.14159265358979323846;
static const float kTwoPi = 6.28318530717958647692;
// 4-point Gauss-Legendre quadrature nodes and weights on [-1, +1] (Abramowitz & Stegun 1964, Table 25.4).
static const float kGaussLegendreNodeInner = 0.33998104358485626480;
static const float kGaussLegendreNodeOuter = 0.86113631159405257522;
static const float kGaussLegendreWeightInner = 0.65214515486254614263;
static const float kGaussLegendreWeightOuter = 0.34785484513745385737;
static const float kMaximumDeclinationPanelRadians = 1.04719755119659774615; // pi / 3
static const float kMaximumRemainderPanelRadians = 0.05;

float wrapAngleMinusPiPiGpu(float angleRadians) {
    float wrapped = angleRadians - kTwoPi * floor((angleRadians + kPi) / kTwoPi);
    if (wrapped <= -kPi) {
        wrapped += kTwoPi;
    } else if (wrapped > kPi) {
        wrapped -= kTwoPi;
    }
    return wrapped;
}

// Evaluates sinc(x) = sin(x) / x with full 24-bit FP32 relative precision for all finite angles (#128).
// Direct3D / HLSL hardware sin(x) only guarantees an absolute error bound (<= 0.0008 per the Microsoft
// Direct3D Functional Specification), so dividing hardware sin(0.5 * deltaHourAngle) by deltaHourAngle
// at 60 Hz live steps (~1.2e-6 rad) amplifies ~4e-8 absolute SFU quantization into a multi-percent flux error.
// For |x| <= 0.5 rad, the 4-term Maclaurin polynomial (Abramowitz & Stegun 1964, §4.3.65) has relative
// truncation error <= 0.5^8 / 9! = 1.08e-8 (< 0.1 FP32 ULP) with zero SFU instructions.
float computeAccurateSincGpu(float angleRadians) {
    const float absoluteAngleRadians = abs(angleRadians);
    if (absoluteAngleRadians <= 0.5) {
        const float angleSquared = angleRadians * angleRadians;
        return 1.0 - angleSquared * (
            (1.0 / 6.0) - angleSquared * (
                (1.0 / 120.0) - angleSquared * (1.0 / 5040.0)
            )
        );
    }
    return sin(angleRadians) / angleRadians;
}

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
    const float sunsetHourAngleRadians = acos(clamp(-sineProduct / cosineProduct, -1.0, 1.0));
    const float dailyMeanCosineZenith =
        (sineProduct * sunsetHourAngleRadians + cosineProduct * sin(sunsetHourAngleRadians)) / kPi;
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

float integrateStaticHourAngleOverLongitudeIntervalGpu(
    float latitudeSine,
    float latitudeCosine,
    float hourAngleCosine,
    float sineAxialObliquity,
    float startLongitudeRadians,
    float endLongitudeRadians
) {
    const float totalSpanRadians = endLongitudeRadians - startLongitudeRadians;
    if (totalSpanRadians <= 0.0) {
        const float sineDeclination = clamp(sineAxialObliquity * sin(startLongitudeRadians), -1.0, 1.0);
        const float cosineDeclination = sqrt(max(0.0, 1.0 - sineDeclination * sineDeclination));
        return max(0.0, latitudeSine * sineDeclination + latitudeCosine * cosineDeclination * hourAngleCosine);
    }
    const int sampleCount = clamp(int(ceil(totalSpanRadians / 0.05)), 4, 256);
    const float stepRadians = totalSpanRadians / float(sampleCount);
    float cosineZenithSum = 0.0;
    for (int sampleIndex = 0; sampleIndex < sampleCount; ++sampleIndex) {
        const float sampleLongitude = startLongitudeRadians + (float(sampleIndex) + 0.5) * stepRadians;
        const float sineDeclination = clamp(sineAxialObliquity * sin(sampleLongitude), -1.0, 1.0);
        const float cosineDeclination = sqrt(max(0.0, 1.0 - sineDeclination * sineDeclination));
        cosineZenithSum +=
            max(0.0, latitudeSine * sineDeclination + latitudeCosine * cosineDeclination * hourAngleCosine);
    }
    return cosineZenithSum / float(sampleCount);
}

// Continuous phase-aware top-of-atmosphere INCIDENT solar flux [W/m^2] (before surface albedo)
// over [t0, t0 + dt] accounting for evolving orbital declination across macro-steps with zero
// 300 s branch discontinuity and exact polar-transition splitting (Berger 1978; NOAA; Abramowitz & Stegun 1964, #79, #80).
float computeContinuousArcIncidentSolarFluxGpu(
    float3 unitNormal,
    float4 sunDirectionAndSolarConstant,
    float4 solarArcPhaseParameters,
    float4 solarArcGeometryParameters
) {
    const float solarConstant = sunDirectionAndSolarConstant.w;
    if (solarConstant <= 0.0) {
        return 0.0;
    }
    const float latitudeSine = clamp(unitNormal.y, -1.0, 1.0);
    const float latitudeCosine = sqrt(max(0.0, 1.0 - latitudeSine * latitudeSine));
    const float cellWestLongitudeRadians = (latitudeCosine > 1.0e-6) ? atan2(unitNormal.z, unitNormal.x) : 0.0;
    const float startHourAngleRadians = wrapAngleMinusPiPiGpu(solarArcPhaseParameters.x - cellWestLongitudeRadians);
    const float fullSolarDayCount = max(0.0, solarArcPhaseParameters.y);
    const float remainderDeltaHourAngleRadians = max(0.0, solarArcPhaseParameters.z);
    const float totalDeltaHourAngleRadians = max(0.0, solarArcPhaseParameters.w);

    const float startOrbitalLongitudeRadians = solarArcGeometryParameters.x;
    const float deltaOrbitalLongitudeRadians = max(0.0, solarArcGeometryParameters.y);
    const float sineAxialObliquity = solarArcGeometryParameters.z;
    const float midpointSineDeclination = solarArcGeometryParameters.w;

    // Zero-overhead fast path for 60 Hz live steps, short sub-hour arcs, and zero-obliquity orbits.
    if (abs(deltaOrbitalLongitudeRadians * sineAxialObliquity) <= 1.0e-6) {
        if (totalDeltaHourAngleRadians <= 1.0e-7) {
            const float clampedSineDeclination = clamp(midpointSineDeclination, -1.0, 1.0);
            const float cosineDeclination = sqrt(max(0.0, 1.0 - clampedSineDeclination * clampedSineDeclination));
            return solarConstant * max(
                0.0,
                latitudeSine * clampedSineDeclination +
                    latitudeCosine * cosineDeclination * cos(startHourAngleRadians + 0.5 * totalDeltaHourAngleRadians)
            );
        }
        const float fullDayContribution = (fullSolarDayCount > 0.0)
            ? ((kTwoPi * fullSolarDayCount / totalDeltaHourAngleRadians) *
               computeDailyMeanCosineZenithAtDeclinationGpu(latitudeSine, latitudeCosine, midpointSineDeclination))
            : 0.0;
        const float remainderIntegral = integrateSunlitRemainderArcAtDeclinationGpu(
            startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine, midpointSineDeclination
        );
        return solarConstant * max(0.0, fullDayContribution + remainderIntegral / totalDeltaHourAngleRadians);
    }

    const float endOrbitalLongitudeRadians = startOrbitalLongitudeRadians + deltaOrbitalLongitudeRadians;
    if (totalDeltaHourAngleRadians <= 1.0e-7) {
        const float meanCosineZenith = integrateStaticHourAngleOverLongitudeIntervalGpu(
            latitudeSine,
            latitudeCosine,
            cos(startHourAngleRadians),
            sineAxialObliquity,
            startOrbitalLongitudeRadians,
            endOrbitalLongitudeRadians
        );
        return solarConstant * meanCosineZenith;
    }

    const float fullDaysFraction = clamp((kTwoPi * fullSolarDayCount) / totalDeltaHourAngleRadians, 0.0, 1.0);
    const float fullDaysEndLongitudeRadians =
        startOrbitalLongitudeRadians + deltaOrbitalLongitudeRadians * fullDaysFraction;
    const float fullDayContribution =
        (fullSolarDayCount > 0.0 && fullDaysEndLongitudeRadians > startOrbitalLongitudeRadians)
            ? (fullDaysFraction * integrateDailyMeanCosineZenithOverLongitudeIntervalGpu(
                                      latitudeSine,
                                      latitudeCosine,
                                      sineAxialObliquity,
                                      startOrbitalLongitudeRadians,
                                      fullDaysEndLongitudeRadians
                                  ))
            : 0.0;
    const float remainderIntegral = integrateSunlitRemainderArcWithEvolvingDeclinationGpu(
        startHourAngleRadians,
        remainderDeltaHourAngleRadians,
        latitudeSine,
        latitudeCosine,
        sineAxialObliquity,
        fullDaysEndLongitudeRadians,
        endOrbitalLongitudeRadians
    );
    const float meanCosineZenith = max(0.0, fullDayContribution + remainderIntegral / totalDeltaHourAngleRadians);
    return solarConstant * meanCosineZenith;
}

float computeSurfaceSolarAlbedoGpu(GpuMaterialParameters material) {
    return clamp(dot(material.opticalSurfaceAndEmission.xyz, float3(0.2126, 0.7152, 0.0722)), 0.0, 0.95);
}

float computeInstantaneousSolarFluxGpu(
    float3 unitNormal,
    float3 sunDirectionUnit,
    float solarConstantWattsPerSquareMeter,
    float surfaceAlbedo
) {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const float absorptivity = clamp(1.0 - surfaceAlbedo, 0.0, 1.0);
    const float cosineZenith = max(0.0, dot(unitNormal, sunDirectionUnit));
    return absorptivity * solarConstantWattsPerSquareMeter * cosineZenith;
}

// Shifted cooling antiderivative Psi_cool(u) = Psi(u) - pi/4 = 1/4 ln((u+1)/(u-1)) - 1/2 atan(1/u) for u > 1.
// Uses the exact odd-4k+3 power series in x = 1/u for u >= 2 so large u = T / T_eq (polar twilight / hot magma)
// suffers zero FP32 cancellation against pi/4 (#109).
float evaluateCoolingRadiativeAntiderivativeGpu(float normalizedTemperature) {
    const float u = max(normalizedTemperature, 1.0 + 1.0e-6);
    if (u >= 2.0) {
        const float x = 1.0 / u;
        const float x2 = x * x;
        const float x4 = x2 * x2;
        return (x * x2) * (
            (1.0 / 3.0) + x4 * ((1.0 / 7.0) + x4 * ((1.0 / 11.0) + x4 * ((1.0 / 15.0) + x4 * (1.0 / 19.0))))
        );
    }
    const float dist = max(u - 1.0, 1.0e-6);
    return 0.25 * log((u + 1.0) / dist) - 0.5 * atan(1.0 / u);
}

// Warming antiderivative Psi_warm(u) = 1/4 ln((1+u)/(1-u)) + 1/2 atan(u) for u in [0, 1).
float evaluateWarmingRadiativeAntiderivativeGpu(float normalizedTemperature) {
    const float u = clamp(normalizedTemperature, 0.0, 1.0 - 1.0e-6);
    const float dist = max(1.0 - u, 1.0e-6);
    return 0.25 * log((1.0 + u) / dist) + 0.5 * atan(u);
}

float solveSinglePhaseRadiativeBalanceGpu(
    float startTemp,
    float equilibriumTemp,
    float rateCoefficient,
    float deltaSeconds
) {
    if (deltaSeconds <= 0.0 || rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return startTemp;
    }
    if (abs(startTemp - equilibriumTemp) <= 1.0e-5 * max(equilibriumTemp, 1.0)) {
        return equilibriumTemp;
    }
    const float t0 = max(startTemp, 1.0e-3);
    const float teq = equilibriumTemp;
    const float t0Sq = t0 * t0;
    const float teqSq = teq * teq;
    const float initialRate = rateCoefficient * (teqSq * teqSq - t0Sq * t0Sq);
    const float stiffness = 4.0 * rateCoefficient * t0 * t0 * t0 * deltaSeconds;
    if (abs(initialRate * deltaSeconds) < 1.0e-3 * max(t0, teq) && stiffness < 1.0e-2) {
        const float taylorTemp = t0 + initialRate * deltaSeconds * (1.0 - 0.5 * stiffness);
        return (t0 > teq) ? clamp(taylorTemp, teq, t0) : clamp(taylorTemp, t0, teq);
    }

    const float u0 = t0 / teq;
    const bool isCooling = (u0 > 1.0);
    const float tau = ((rateCoefficient * teq) * (teq * teq)) * deltaSeconds;
    const float startPsi = isCooling
        ? evaluateCoolingRadiativeAntiderivativeGpu(u0)
        : evaluateWarmingRadiativeAntiderivativeGpu(u0);
    const float targetPsi = startPsi + tau;
    if (targetPsi > 12.0) {
        return teq;
    }

    float low = isCooling ? (1.0 + 1.0e-5) : u0;
    float high = isCooling ? u0 : (1.0 - 1.0e-5);
    float u = 0.5 * (low + high);
    if (isCooling) {
        // Exact asymptotic T^-3 initial guess eliminates catastrophic iteration-0 halving at large u0 (#109).
        const float invU0Cubed = 1.0 / ((u0 * u0) * u0);
        const float uAsym = pow(invU0Cubed + 3.0 * tau, -1.0 / 3.0);
        if (uAsym > low && uAsym < high) {
            u = uAsym;
        } else if (targetPsi > 1.0) {
            const float uExp = 1.0 + 2.0 * exp(-4.0 * targetPsi);
            if (uExp > low && uExp < high) {
                u = uExp;
            }
        }
    }
    const float residualTolerance = 1.0e-6 * max(targetPsi, 1.0e-30);
    for (int iter = 0; iter < 12; ++iter) {
        const float psiVal = isCooling
            ? evaluateCoolingRadiativeAntiderivativeGpu(u)
            : evaluateWarmingRadiativeAntiderivativeGpu(u);
        const float residual = psiVal - targetPsi;
        if (abs(residual) <= residualTolerance || (high - low) <= 1.0e-6 * max(u, 1.0)) {
            break;
        }
        const float uSq = u * u;
        if (isCooling) {
            if (residual > 0.0) low = u; else high = u;
            const float cand = u + residual * (uSq * uSq - 1.0);
            u = (cand > low && cand < high) ? cand : (0.5 * (low + high));
        } else {
            if (residual < 0.0) low = u; else high = u;
            const float cand = u - residual * (1.0 - uSq * uSq);
            u = (cand > low && cand < high) ? cand : (0.5 * (low + high));
        }
    }
    const float resultTemp = u * teq;
    return isCooling ? clamp(resultTemp, teq, t0) : clamp(resultTemp, t0, teq);
}

float computeTimeToReachTemperatureGpu(float startTemp, float targetTemp, float equilibriumTemp, float rateCoefficient) {
    if (rateCoefficient <= 0.0 || equilibriumTemp <= 0.0) {
        return 1.0e38;
    }
    const bool validCooling = (startTemp > targetTemp && targetTemp > equilibriumTemp);
    const bool validWarming = (startTemp < targetTemp && targetTemp < equilibriumTemp);
    if (!validCooling && !validWarming) {
        return 1.0e38;
    }
    const float deltaPsi = validCooling
        ? (evaluateCoolingRadiativeAntiderivativeGpu(targetTemp / equilibriumTemp) -
           evaluateCoolingRadiativeAntiderivativeGpu(startTemp / equilibriumTemp))
        : (evaluateWarmingRadiativeAntiderivativeGpu(targetTemp / equilibriumTemp) -
           evaluateWarmingRadiativeAntiderivativeGpu(startTemp / equilibriumTemp));
    return (deltaPsi > 0.0) ? (deltaPsi / (((rateCoefficient * equilibriumTemp) * (equilibriumTemp * equilibriumTemp)))) : 1.0e38;
}

// 3-regime analytical Stefan-Boltzmann + solar heating enthalpy balance returning exact (netDeltaTheta, absorbedSolarTheta, radiatedTheta).
// Uses the caller-supplied optical-phase thermalEmissivity rather than the thermodynamic parent slot (#118).
void computeNetRadiativeBalanceEnthalpyGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    float thermalEmissivity,
    float thermalLayerDepthMeters,
    float absorbedSolarFluxWattsPerSquareMeter,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaThetaOut,
    out float absorbedSolarThetaOut,
    out float radiatedThetaOut
) {
    netDeltaThetaOut = 0.0;
    absorbedSolarThetaOut = 0.0;
    radiatedThetaOut = 0.0;
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || thermalEmissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return;
    }

    const float solarFlux = max(0.0, absorbedSolarFluxWattsPerSquareMeter);
    if (solarFlux <= 0.0) {
        const float drop = computeRadiativeEnthalpyDropKelvin(
            initialTheta, thermoMaterial, thermalEmissivity, thermalLayerDepthMeters, spaceTemperatureKelvin, deltaSeconds
        );
        netDeltaThetaOut = -drop;
        absorbedSolarThetaOut = 0.0;
        radiatedThetaOut = drop;
        return;
    }

    const float absorbedSolarTheta = (solarFlux * invVolHeatCap / thermalLayerDepthMeters) * deltaSeconds;
    const float spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const float equilibriumTemp = pow(
        spaceSq * spaceSq + solarFlux / (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
        0.25
    );
    const float baseRate =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) / thermalLayerDepthMeters;
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const float rawSolidRatio = thermoMaterial.phaseThermalParameters.x;
    const float solidHeatCapacityRatio = (latentTemp > 0.0 && rawSolidRatio > 0.0) ? rawSolidRatio : 1.0;
    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float meltingInterval = liquidus - solidus;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float enthalpySolidus = solidHeatCapacityRatio * solidus;
    const float liquidEnthalpyOffset =
        latentTemp - 0.5 * (1.0 - solidHeatCapacityRatio) * (solidus + liquidus);
    const float enthalpyLiquidus = liquidus + liquidEnthalpyOffset;
    const float spaceSpecificEnthalpy = (latentTemp <= 0.0)
        ? spaceTemperatureKelvin
        : ((spaceTemperatureKelvin <= solidus)
               ? (solidHeatCapacityRatio * spaceTemperatureKelvin)
               : ((spaceTemperatureKelvin >= liquidus)
                      ? (spaceTemperatureKelvin + liquidEnthalpyOffset)
                      : (enthalpySolidus +
                         ((spaceTemperatureKelvin - solidus) / max(meltingInterval, 1.0e-6)) *
                             (enthalpyLiquidus - enthalpySolidus))));

    float theta = max(initialTheta, spaceSpecificEnthalpy);
    float startTemp = theta;
    if (latentTemp > 0.0) {
        if (theta <= enthalpySolidus) {
            startTemp = theta / solidHeatCapacityRatio;
        } else if (theta >= enthalpyLiquidus) {
            startTemp = theta - liquidEnthalpyOffset;
        } else {
            startTemp =
                solidus + ((theta - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval;
        }
    }

    // Zero-cancellation small-step Taylor path for live 60 Hz steps (preserves full 24-bit mantissa of tiny deltas).
    const float outgoingFlux0 =
        computeOutgoingRadiativeFluxWattsPerSquareMeter(thermalEmissivity, startTemp, spaceTemperatureKelvin);
    const float netRate0 = (solarFlux - outgoingFlux0) * invVolHeatCap / thermalLayerDepthMeters;
    const float linearDeltaTheta = netRate0 * deltaSeconds;
    const bool inMush = (latentTemp > 0.0 && theta > enthalpySolidus && theta < enthalpyLiquidus);
    const bool inIsothermalPlateau = inMush && (meltingInterval <= 1.0e-4);
    const float effHeatCapScale = (latentTemp <= 0.0)
        ? 1.0
        : ((theta <= enthalpySolidus)
               ? solidHeatCapacityRatio
               : ((inMush && meltingInterval > 1.0e-4)
                      ? (mushSensibleHeatCapacityRatio + latentTemp / meltingInterval)
                      : 1.0));
    const float stiffness0 = inIsothermalPlateau
        ? 0.0
        : (4.0 * (baseRate / effHeatCapScale) * startTemp * startTemp * startTemp * deltaSeconds);
    const bool staysInsideRegime = (latentTemp <= 0.0) ||
        (theta > enthalpyLiquidus + abs(linearDeltaTheta)) ||
        (theta < enthalpySolidus - abs(linearDeltaTheta)) ||
        (inMush && theta + linearDeltaTheta > enthalpySolidus && theta + linearDeltaTheta < enthalpyLiquidus);
    if (abs(linearDeltaTheta) < 1.0e-3 * max(startTemp * min(effHeatCapScale, 1.0), 1.0) &&
        stiffness0 < 1.0e-2 && staysInsideRegime) {
        netDeltaThetaOut = linearDeltaTheta * (1.0 - 0.5 * stiffness0);
        absorbedSolarThetaOut = absorbedSolarTheta;
        radiatedThetaOut = absorbedSolarTheta - netDeltaThetaOut;
        return;
    }

    float remainingSeconds = deltaSeconds;
    if (latentTemp <= 0.0) {
        theta = solveSinglePhaseRadiativeBalanceGpu(theta, equilibriumTemp, baseRate, remainingSeconds);
    } else {
        if (startTemp > equilibriumTemp) {
            if (theta > enthalpyLiquidus && remainingSeconds > 0.0) {
                const float temperature = theta - liquidEnthalpyOffset;
                const float timeToLiquidus = computeTimeToReachTemperatureGpu(temperature, liquidus, equilibriumTemp, baseRate);
                if (remainingSeconds >= timeToLiquidus) {
                    theta = enthalpyLiquidus;
                    remainingSeconds -= timeToLiquidus;
                } else {
                    const float updatedTemperature =
                        solveSinglePhaseRadiativeBalanceGpu(temperature, equilibriumTemp, baseRate, remainingSeconds);
                    theta = updatedTemperature + liquidEnthalpyOffset;
                    remainingSeconds = 0.0;
                }
            }
            if (theta > enthalpySolidus && theta <= enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-4) {
                    const float netOut =
                        computeOutgoingRadiativeFluxWattsPerSquareMeter(thermalEmissivity, solidus, spaceTemperatureKelvin) -
                        solarFlux;
                    if (netOut > 0.0) {
                        const float rate = netOut * invVolHeatCap / thermalLayerDepthMeters;
                        const float timeToSolidus = (theta - enthalpySolidus) / rate;
                        if (remainingSeconds >= timeToSolidus) {
                            theta = enthalpySolidus;
                            remainingSeconds -= timeToSolidus;
                        } else {
                            theta -= rate * remainingSeconds;
                            remainingSeconds = 0.0;
                        }
                    } else {
                        remainingSeconds = 0.0;
                    }
                } else {
                    const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                    const float temperature =
                        solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const float timeToSolidus =
                        computeTimeToReachTemperatureGpu(temperature, solidus, equilibriumTemp, baseRate / effectiveScale);
                    if (remainingSeconds >= timeToSolidus) {
                        theta = enthalpySolidus;
                        remainingSeconds -= timeToSolidus;
                    } else {
                        const float updatedTemperature = solveSinglePhaseRadiativeBalanceGpu(
                            temperature, equilibriumTemp, baseRate / effectiveScale, remainingSeconds
                        );
                        const float updatedMeltFraction = clamp((updatedTemperature - solidus) / meltingInterval, 0.0, 1.0);
                        theta = enthalpySolidus + updatedMeltFraction * (enthalpyLiquidus - enthalpySolidus);
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta <= enthalpySolidus && remainingSeconds > 0.0) {
                const float solidTemperature = theta / solidHeatCapacityRatio;
                const float updatedSolidTemperature = solveSinglePhaseRadiativeBalanceGpu(
                    solidTemperature, equilibriumTemp, baseRate / solidHeatCapacityRatio, remainingSeconds
                );
                theta = solidHeatCapacityRatio * updatedSolidTemperature;
            }
        } else if (startTemp < equilibriumTemp) {
            if (theta < enthalpySolidus && remainingSeconds > 0.0) {
                const float solidTemperature = theta / solidHeatCapacityRatio;
                const float timeToSolidus = computeTimeToReachTemperatureGpu(
                    solidTemperature, solidus, equilibriumTemp, baseRate / solidHeatCapacityRatio
                );
                if (remainingSeconds >= timeToSolidus) {
                    theta = enthalpySolidus;
                    remainingSeconds -= timeToSolidus;
                } else {
                    const float updatedSolidTemperature = solveSinglePhaseRadiativeBalanceGpu(
                        solidTemperature, equilibriumTemp, baseRate / solidHeatCapacityRatio, remainingSeconds
                    );
                    theta = solidHeatCapacityRatio * updatedSolidTemperature;
                    remainingSeconds = 0.0;
                }
            }
            if (theta >= enthalpySolidus && theta < enthalpyLiquidus && remainingSeconds > 0.0) {
                if (meltingInterval <= 1.0e-4) {
                    const float netIn =
                        solarFlux -
                        computeOutgoingRadiativeFluxWattsPerSquareMeter(thermalEmissivity, solidus, spaceTemperatureKelvin);
                    if (netIn > 0.0) {
                        const float rate = netIn * invVolHeatCap / thermalLayerDepthMeters;
                        const float timeToLiquidus = (enthalpyLiquidus - theta) / rate;
                        if (remainingSeconds >= timeToLiquidus) {
                            theta = enthalpyLiquidus;
                            remainingSeconds -= timeToLiquidus;
                        } else {
                            theta += rate * remainingSeconds;
                            remainingSeconds = 0.0;
                        }
                    } else {
                        remainingSeconds = 0.0;
                    }
                } else {
                    const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                    const float temperature =
                        solidus + ((theta - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) * meltingInterval;
                    const float timeToLiquidus =
                        computeTimeToReachTemperatureGpu(temperature, liquidus, equilibriumTemp, baseRate / effectiveScale);
                    if (remainingSeconds >= timeToLiquidus) {
                        theta = enthalpyLiquidus;
                        remainingSeconds -= timeToLiquidus;
                    } else {
                        const float updatedTemperature = solveSinglePhaseRadiativeBalanceGpu(
                            temperature, equilibriumTemp, baseRate / effectiveScale, remainingSeconds
                        );
                        const float updatedMeltFraction = clamp((updatedTemperature - solidus) / meltingInterval, 0.0, 1.0);
                        theta = enthalpySolidus + updatedMeltFraction * (enthalpyLiquidus - enthalpySolidus);
                        remainingSeconds = 0.0;
                    }
                }
            }
            if (theta >= enthalpyLiquidus && remainingSeconds > 0.0) {
                const float liquidTemperature = theta - liquidEnthalpyOffset;
                const float updatedLiquidTemperature = solveSinglePhaseRadiativeBalanceGpu(
                    liquidTemperature, equilibriumTemp, baseRate, remainingSeconds
                );
                theta = updatedLiquidTemperature + liquidEnthalpyOffset;
            }
        }
    }

    netDeltaThetaOut = theta - initialTheta;
    absorbedSolarThetaOut = absorbedSolarTheta;
    radiatedThetaOut = absorbedSolarTheta - netDeltaThetaOut;
}

// Phase-coupled analytical net radiative balance (Budyko 1969 ice-albedo feedback, #83; phase-coupled thermal emissivity, #118):
// splits the step exactly at theta_lockup whenever freezing or melting crosses an optical albedo or emissivity change.
void computePhaseCoupledRadiativeBalanceGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    float thermalLayerDepthMeters,
    float incidentSolarFluxWattsPerSquareMeter,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaThetaOut,
    out float absorbedSolarThetaOut,
    out float radiatedThetaOut
) {
    const float incidentFlux = max(0.0, incidentSolarFluxWattsPerSquareMeter);
    const float invVolHeatCap = thermoMaterial.heatCapacityAndConductivity.y;
    const float latentTemp = computeLatentTemperatureEquivalentKelvin(thermoMaterial);
    const bool hasPhaseTransition = (latentTemp > 0.0);
    const float rawSolidRatio = thermoMaterial.phaseThermalParameters.x;
    const float solidHeatCapacityRatio = (hasPhaseTransition && rawSolidRatio > 0.0) ? rawSolidRatio : 1.0;
    const float solidus = thermoMaterial.densityAndThermodynamics.z;
    const float liquidus = max(thermoMaterial.densityAndThermodynamics.w, solidus);
    const float meltingInterval = liquidus - solidus;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float enthalpySolidus = solidHeatCapacityRatio * solidus;
    const float liquidEnthalpyOffset =
        latentTemp - 0.5 * (1.0 - solidHeatCapacityRatio) * (solidus + liquidus);
    const float enthalpyLiquidus = liquidus + liquidEnthalpyOffset;
    const float lockupMeltFraction = 1.0 - kRheologicalLockupSolidFraction;
    const float enthalpyLockup = enthalpySolidus + lockupMeltFraction * (enthalpyLiquidus - enthalpySolidus);
    const float lockupTemperature = solidus + lockupMeltFraction * meltingInterval;

    const bool startsLocked = hasPhaseTransition && (initialTheta <= enthalpyLockup);
    const float startAlbedo = hasPhaseTransition
        ? (startsLocked ? solidSurfaceAlbedo : liquidSurfaceAlbedo)
        : computeSurfaceSolarAlbedoGpu(thermoMaterial);
    const float startEmissivity = hasPhaseTransition
        ? (startsLocked ? solidThermalEmissivity : liquidThermalEmissivity)
        : thermoMaterial.opticalSurfaceAndEmission.w;
    const float flux1 = clamp(1.0 - startAlbedo, 0.0, 1.0) * incidentFlux;
    const bool hasAlbedoTransition = (incidentFlux > 0.0) && (abs(liquidSurfaceAlbedo - solidSurfaceAlbedo) > 1.0e-5);
    const bool hasEmissivityTransition = abs(liquidThermalEmissivity - solidThermalEmissivity) > 1.0e-5;

    if (deltaSeconds <= 0.0 || startEmissivity <= 0.0 || invVolHeatCap <= 0.0 || thermalLayerDepthMeters <= 0.0 ||
        !hasPhaseTransition || (!hasAlbedoTransition && !hasEmissivityTransition)) {
        computeNetRadiativeBalanceEnthalpyGpu(
            initialTheta,
            thermoMaterial,
            startEmissivity,
            thermalLayerDepthMeters,
            flux1,
            spaceTemperatureKelvin,
            deltaSeconds,
            netDeltaThetaOut,
            absorbedSolarThetaOut,
            radiatedThetaOut
        );
        return;
    }

    const float baseRate =
        (startEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) /
        thermalLayerDepthMeters;
    const float spaceSq = spaceTemperatureKelvin * spaceTemperatureKelvin;
    const float teq1 = (flux1 > 0.0)
        ? pow(
              spaceSq * spaceSq + flux1 / (startEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
              0.25
          )
        : spaceTemperatureKelvin;
    const float spaceSpecificEnthalpy = (spaceTemperatureKelvin <= solidus)
        ? (solidHeatCapacityRatio * spaceTemperatureKelvin)
        : ((spaceTemperatureKelvin >= liquidus)
               ? (spaceTemperatureKelvin + liquidEnthalpyOffset)
               : (enthalpySolidus +
                  ((spaceTemperatureKelvin - solidus) / max(meltingInterval, 1.0e-6)) *
                      (enthalpyLiquidus - enthalpySolidus)));
    const float theta0 = max(initialTheta, spaceSpecificEnthalpy);

    float timeToLockup = 1.0e38;
    if (!startsLocked && theta0 > enthalpyLockup) {
        if (meltingInterval <= 1.0e-4) {
            const float netOut =
                computeOutgoingRadiativeFluxWattsPerSquareMeter(startEmissivity, solidus, spaceTemperatureKelvin) - flux1;
            if (netOut > 0.0) {
                float timeInLiquid = 0.0;
                if (theta0 > enthalpyLiquidus) {
                    timeInLiquid = computeTimeToReachTemperatureGpu(
                        theta0 - liquidEnthalpyOffset, liquidus, teq1, baseRate
                    );
                }
                const float timeInMush =
                    (min(theta0, enthalpyLiquidus) - enthalpyLockup) / (netOut * invVolHeatCap / thermalLayerDepthMeters);
                timeToLockup = timeInLiquid + timeInMush;
            }
        } else if (teq1 < lockupTemperature) {
            float timeInLiquid = 0.0;
            if (theta0 > enthalpyLiquidus) {
                timeInLiquid = computeTimeToReachTemperatureGpu(
                    theta0 - liquidEnthalpyOffset, liquidus, teq1, baseRate
                );
            }
            const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
            const float mushTemperature = (theta0 >= enthalpyLiquidus)
                ? liquidus
                : (solidus + ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval);
            const float timeInMush =
                computeTimeToReachTemperatureGpu(mushTemperature, lockupTemperature, teq1, baseRate / effectiveScale);
            timeToLockup = timeInLiquid + timeInMush;
        }
    } else if (startsLocked && theta0 <= enthalpyLockup) {
        if (meltingInterval <= 1.0e-4) {
            const float netIn =
                flux1 - computeOutgoingRadiativeFluxWattsPerSquareMeter(startEmissivity, solidus, spaceTemperatureKelvin);
            if (netIn > 0.0) {
                float timeInSolid = 0.0;
                if (theta0 < enthalpySolidus) {
                    timeInSolid = computeTimeToReachTemperatureGpu(
                        theta0 / solidHeatCapacityRatio, solidus, teq1, baseRate / solidHeatCapacityRatio
                    );
                }
                const float timeInMush = (theta0 >= enthalpyLockup)
                    ? 0.0
                    : ((enthalpyLockup - max(theta0, enthalpySolidus)) / (netIn * invVolHeatCap / thermalLayerDepthMeters));
                timeToLockup = timeInSolid + timeInMush;
            }
        } else if (teq1 > lockupTemperature) {
            float timeInSolid = 0.0;
            if (theta0 < enthalpySolidus) {
                timeInSolid = computeTimeToReachTemperatureGpu(
                    theta0 / solidHeatCapacityRatio, solidus, teq1, baseRate / solidHeatCapacityRatio
                );
            }
            const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
            const float mushTemperature = (theta0 <= enthalpySolidus)
                ? solidus
                : (solidus + ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) * meltingInterval);
            const float timeInMush = (theta0 >= enthalpyLockup || mushTemperature >= lockupTemperature)
                ? 0.0
                : computeTimeToReachTemperatureGpu(mushTemperature, lockupTemperature, teq1, baseRate / effectiveScale);
            timeToLockup = timeInSolid + timeInMush;
        }
    }

    if (timeToLockup >= deltaSeconds) {
        computeNetRadiativeBalanceEnthalpyGpu(
            initialTheta,
            thermoMaterial,
            startEmissivity,
            thermalLayerDepthMeters,
            flux1,
            spaceTemperatureKelvin,
            deltaSeconds,
            netDeltaThetaOut,
            absorbedSolarThetaOut,
            radiatedThetaOut
        );
        return;
    }

    const float clampedCross = clamp(timeToLockup, 0.0, deltaSeconds);
    const float absorbed1 = (flux1 * invVolHeatCap / thermalLayerDepthMeters) * clampedCross;
    const float delta1 = enthalpyLockup - initialTheta;
    const float remainingSeconds = deltaSeconds - clampedCross;
    const float switchedAlbedo = startsLocked ? liquidSurfaceAlbedo : solidSurfaceAlbedo;
    const float switchedEmissivity = startsLocked ? liquidThermalEmissivity : solidThermalEmissivity;
    const float flux2 = clamp(1.0 - switchedAlbedo, 0.0, 1.0) * incidentFlux;
    const float lockupOutFlux =
        computeOutgoingRadiativeFluxWattsPerSquareMeter(switchedEmissivity, lockupTemperature, spaceTemperatureKelvin);
    const bool continuesPastLockup =
        (!startsLocked && flux2 < lockupOutFlux) || (startsLocked && flux2 > lockupOutFlux);

    if (continuesPastLockup && remainingSeconds > 0.0) {
        float netDelta2 = 0.0;
        float absorbed2 = 0.0;
        float radiated2 = 0.0;
        computeNetRadiativeBalanceEnthalpyGpu(
            enthalpyLockup,
            thermoMaterial,
            switchedEmissivity,
            thermalLayerDepthMeters,
            flux2,
            spaceTemperatureKelvin,
            remainingSeconds,
            netDelta2,
            absorbed2,
            radiated2
        );
        netDeltaThetaOut = delta1 + netDelta2;
        absorbedSolarThetaOut = absorbed1 + absorbed2;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    } else {
        const float eqThetaFlux = (lockupOutFlux * invVolHeatCap / thermalLayerDepthMeters) * remainingSeconds;
        netDeltaThetaOut = delta1;
        absorbedSolarThetaOut = absorbed1 + eqThetaFlux;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    }
}

// Applies exact symmetric 48-bit double-single updates to H, R, and S:
//   (H_hi, H_lo) += appliedNetDeltaH,  (S_hi, S_lo) += appliedSolarH,  (R_hi, R_lo) += appliedRadiatedH
// preserving H + R - S == H_0 to full 48-bit precision across 60 Hz steps and +10y jumps.
void applyDoubleSingleNetRadiativeBalance(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    inout float solarHigh,
    inout float solarLow,
    float minimumEnthalpy,
    float maximumEnthalpy,
    float requestedNetDeltaEnthalpy,
    float absorbedSolarEnthalpy
) {
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maximumEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedNetDelta = clamp(requestedNetDeltaEnthalpy, -maxDropAvailable, maxGainAvailable);

    // Accumulate solar and negative net enthalpy delta directly in 48-bit double-single so
    // H + R - S == H_0 holds to full 48-bit precision even over 1 kyr - 1 Myr steps where
    // absorbedSolarEnthalpy >> |appliedNetDelta| (#97).
    if (appliedNetDelta != 0.0) {
        addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
        addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, -appliedNetDelta);
    }
    if (absorbedSolarEnthalpy != 0.0) {
        addDoubleSingleFastMathSafe(solarHigh, solarLow, absorbedSolarEnthalpy);
        addDoubleSingleFastMathSafe(radiatedHigh, radiatedLow, absorbedSolarEnthalpy);
    }
}
