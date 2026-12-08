#pragma once
// Cohesive GPU continuous phase-aware evolving-declination solar arc (Berger 1978; NOAA; Abramowitz & Stegun 1964), small-angle sinc accuracy (#128), unified 3-regime cancellation-free radiative balance (#109, #133), phase-coupled albedo/emissivity balance (Budyko 1969; #118), and 48-bit budget helpers (1098 lines).
#include "simulation/PhaseEquilibriumCommon.slang"

static const float kPi = 3.14159265358979323846;
static const float kTwoPi = 6.28318530717958647692;
// 4-point Gauss-Legendre quadrature nodes and weights on [-1, +1] (Abramowitz & Stegun 1964, Table 25.4).
static const float kGaussLegendreNodeInner = 0.33998104358485626480;
static const float kGaussLegendreNodeOuter = 0.86113631159405257522;
static const float kGaussLegendreWeightInner = 0.65214515486254614263;
static const float kGaussLegendreWeightOuter = 0.34785484513745385737;
// #163 calibrates normalized absorbed dose against independent zenith samples. See docs/architecture.md.
// Four daily-mean samples per smooth segment keep the high-tilt solstice error within 5e-5 at pi / 3.
static const float kMaximumDeclinationPanelRadians = 1.04719755119659774615; // pi / 3
// A 0.05 rad midpoint-declination segment stays within 1.5e-3 in the measured polar remainder cases.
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

float computeStaticHourAngleCosineZenithGpu(
    float latitudeSine,
    float latitudeCosine,
    float hourAngleCosine,
    float sineAxialObliquity,
    float longitudeRadians
) {
    const float sineDeclination = clamp(sineAxialObliquity * sin(longitudeRadians), -1.0, 1.0);
    const float cosineDeclination = sqrt(max(0.0, 1.0 - sineDeclination * sineDeclination));
    return max(0.0, latitudeSine * sineDeclination + latitudeCosine * cosineDeclination * hourAngleCosine);
}

float integrateStaticHourAngleOverLongitudeIntervalGpu(
    float latitudeSine,
    float latitudeCosine,
    float hourAngleCosine,
    float sineAxialObliquity,
    float startLongitudeRadians,
    float longitudeSpanRadians
) {
    if (longitudeSpanRadians <= 0.0) {
        return computeStaticHourAngleCosineZenithGpu(
            latitudeSine, latitudeCosine, hourAngleCosine, sineAxialObliquity, startLongitudeRadians
        );
    }

    // Whole orbits start at any phase and share the mean over [-pi/2, pi/2] because sin(pi - longitude) = sin(longitude).
    // Only the leftover longitude depends on the start phase. Its weight also avoids multiplying by a huge orbit count.
    const bool hasCompleteOrbit = longitudeSpanRadians >= kTwoPi;
    const float remainderSpanRadians = hasCompleteOrbit ? fmod(longitudeSpanRadians, kTwoPi) : longitudeSpanRadians;
    const float remainderFraction = remainderSpanRadians / longitudeSpanRadians;
    const int passCount = (hasCompleteOrbit && remainderSpanRadians > 0.0) ? 2 : 1;
    float meanCosineZenith = 0.0;
    for (int passIndex = 0; passIndex < passCount; ++passIndex) {
        const bool integrateWholeOrbits = hasCompleteOrbit && passIndex == 0;
        const float passStartRadians = integrateWholeOrbits ? (-0.5 * kPi) : startLongitudeRadians;
        const float passSpanRadians = integrateWholeOrbits ? kPi : remainderSpanRadians;
        const float passWeight = integrateWholeOrbits ? (1.0 - remainderFraction) : remainderFraction;
        const int panelCount = max(4, int(ceil(passSpanRadians / kMaximumRemainderPanelRadians)));
        const float panelWidthRadians = passSpanRadians / float(panelCount);
        float cosineZenithSum = 0.0;
        for (int panelIndex = 0; panelIndex < panelCount; ++panelIndex) {
            const float panelMidpointRadians = passStartRadians + (float(panelIndex) + 0.5) * panelWidthRadians;
            cosineZenithSum += computeStaticHourAngleCosineZenithGpu(
                latitudeSine, latitudeCosine, hourAngleCosine, sineAxialObliquity, panelMidpointRadians
            );
        }
        meanCosineZenith += passWeight * (cosineZenithSum / float(panelCount));
    }
    return meanCosineZenith;
}

// Continuous top-of-atmosphere incident solar flux [W/m^2], with evolving declination and exact polar splits
// (Berger 1978; Abramowitz & Stegun 1964, #79, #80). Reflecting a reverse hour-angle sweep preserves
// the zenith projection at each instant because cos(-H) = cos(H) (NOAA Zenith Geometry, #185).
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
    const float hourAngleDirection = (solarArcPhaseParameters.w < 0.0) ? -1.0 : 1.0;
    const float startHourAngleRadians =
        wrapAngleMinusPiPiGpu(hourAngleDirection * (solarArcPhaseParameters.x - cellWestLongitudeRadians));
    const float fullSolarDayCount = max(0.0, solarArcPhaseParameters.y);
    const float remainderDeltaHourAngleRadians = max(0.0, solarArcPhaseParameters.z);
    const float totalDeltaHourAngleRadians = abs(solarArcPhaseParameters.w);

    const float startOrbitalLongitudeRadians = solarArcGeometryParameters.x;
    const float deltaOrbitalLongitudeRadians = max(0.0, solarArcGeometryParameters.y);
    const float sineAxialObliquity = solarArcGeometryParameters.z;
    const float midpointSineDeclination = solarArcGeometryParameters.w;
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
        const float fullDayFraction = (remainderDeltaHourAngleRadians <= 0.0)
            ? 1.0
            : (kTwoPi * fullSolarDayCount / totalDeltaHourAngleRadians);
        const float fullDayContribution = (fullSolarDayCount > 0.0)
            ? (fullDayFraction *
               computeDailyMeanCosineZenithAtDeclinationGpu(latitudeSine, latitudeCosine, midpointSineDeclination))
            : 0.0;
        const float remainderIntegral = integrateSunlitRemainderArcAtDeclinationGpu(
            startHourAngleRadians, remainderDeltaHourAngleRadians, latitudeSine, latitudeCosine, midpointSineDeclination
        );
        return solarConstant * max(0.0, fullDayContribution + remainderIntegral / totalDeltaHourAngleRadians);
    }

    if (totalDeltaHourAngleRadians <= 1.0e-7) {
        const float meanCosineZenith = integrateStaticHourAngleOverLongitudeIntervalGpu(
            latitudeSine,
            latitudeCosine,
            cos(startHourAngleRadians),
            sineAxialObliquity,
            startOrbitalLongitudeRadians,
            deltaOrbitalLongitudeRadians
        );
        return solarConstant * meanCosineZenith;
    }

    const float endOrbitalLongitudeRadians = startOrbitalLongitudeRadians + deltaOrbitalLongitudeRadians;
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

float computeInstantaneousIncidentSolarFluxGpu(
    float3 unitNormal,
    float3 sunDirectionUnit,
    float solarConstantWattsPerSquareMeter
) {
    if (solarConstantWattsPerSquareMeter <= 0.0) {
        return 0.0;
    }
    const float cosineZenith = max(0.0, dot(unitNormal, sunDirectionUnit));
    return solarConstantWattsPerSquareMeter * cosineZenith;
}

// Unified 3-regime analytical Stefan-Boltzmann + constant radiative forcing (solar + background) enthalpy balance
// returning exact (netDeltaThetaOut, absorbedSolarThetaOut, radiatedThetaOut) for both solarFlux == 0 and solarFlux > 0,
// including T_background == 0 and near-equilibrium states with zero step-independent snap (#109, #118, #133).
// Accumulates regime enthalpy deltas directly without subtracting large FP32 enthalpies, preserving 60 Hz precision.
void computeNetRadiativeBalanceEnthalpyGpu(
    float initialSpecificEnthalpyEquivalentKelvin,
    GpuMaterialParameters thermodynamicMaterial,
    float thermalEmissivity,
    float thermalLayerDepthMeters,
    float absorbedSolarFluxWattsPerSquareMeter,
    float spaceTemperatureKelvin,
    float deltaSeconds,
    out float netDeltaEnthalpyOut,
    out float absorbedSolarEnthalpyOut,
    out float radiatedEnthalpyOut
) {
    netDeltaEnthalpyOut = 0.0;
    absorbedSolarEnthalpyOut = 0.0;
    radiatedEnthalpyOut = 0.0;
    const float inverseVolumetricHeatCapacity = thermodynamicMaterial.heatCapacityAndConductivity.y;
    if (deltaSeconds <= 0.0 || inverseVolumetricHeatCapacity <= 0.0 || thermalLayerDepthMeters <= 0.0) {
        return;
    }

    const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
    const float solarFluxWattsPerSquareMeter = max(0.0, absorbedSolarFluxWattsPerSquareMeter);
    const float absorbedSolarEnthalpy =
        (solarFluxWattsPerSquareMeter * inverseVolumetricHeatCapacity / thermalLayerDepthMeters) * deltaSeconds;
    if (thermalEmissivity <= 0.0) {
        // With only shortwave forcing, specific enthalpy grows linearly even across a phase plateau.
        netDeltaEnthalpyOut = absorbedSolarEnthalpy;
        absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
        return;
    }
    const float equilibriumTemperatureKelvin = computeRadiativeEquilibriumTemperatureKelvinGpu(
        clampedSpaceTemperatureKelvin,
        solarFluxWattsPerSquareMeter,
        thermalEmissivity
    );
    const float baseCoolingRate =
        (thermalEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * inverseVolumetricHeatCapacity) /
        thermalLayerDepthMeters;
    const float latentTemperatureEquivalent = computeLatentTemperatureEquivalentKelvin(thermodynamicMaterial);
    const float rawSolidHeatCapacityRatio = thermodynamicMaterial.phaseThermalAndOptical.x;
    const float solidHeatCapacityRatio =
        (latentTemperatureEquivalent > 0.0 && rawSolidHeatCapacityRatio > 0.0) ? rawSolidHeatCapacityRatio : 1.0;
    const float solidusTemperatureKelvin = thermodynamicMaterial.densityAndThermodynamics.z;
    const float liquidusTemperatureKelvin =
        max(thermodynamicMaterial.densityAndThermodynamics.w, solidusTemperatureKelvin);
    const float meltingIntervalKelvin = liquidusTemperatureKelvin - solidusTemperatureKelvin;
    const float mushSensibleHeatCapacityRatio = 0.5 * (solidHeatCapacityRatio + 1.0);
    const float enthalpySolidus = solidHeatCapacityRatio * solidusTemperatureKelvin;
    const float liquidEnthalpyOffset =
        latentTemperatureEquivalent -
        0.5 * (1.0 - solidHeatCapacityRatio) * (solidusTemperatureKelvin + liquidusTemperatureKelvin);
    const float enthalpyLiquidus = liquidusTemperatureKelvin + liquidEnthalpyOffset;

    float currentEnthalpy = max(initialSpecificEnthalpyEquivalentKelvin, 0.0);
    float totalNetDeltaEnthalpy = 0.0;
    float startTemperatureKelvin = currentEnthalpy;
    if (latentTemperatureEquivalent > 0.0) {
        if (currentEnthalpy <= enthalpySolidus) {
            startTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
        } else if (currentEnthalpy >= enthalpyLiquidus) {
            startTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
        } else {
            startTemperatureKelvin =
                solidusTemperatureKelvin +
                ((currentEnthalpy - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                    meltingIntervalKelvin;
        }
    }

    // Zero-cancellation small-step 2nd-order Taylor path for live 60 Hz steps (3rd-order error <= 1.7e-7).
    const float initialOutgoingFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
        thermalEmissivity, startTemperatureKelvin, clampedSpaceTemperatureKelvin
    );
    const float initialNetEnthalpyRate =
        (solarFluxWattsPerSquareMeter - initialOutgoingFlux) * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
    const float linearDeltaEnthalpy = initialNetEnthalpyRate * deltaSeconds;
    const bool startsInMush =
        (latentTemperatureEquivalent > 0.0 && currentEnthalpy > enthalpySolidus && currentEnthalpy < enthalpyLiquidus);
    const bool startsInIsothermalPlateau = startsInMush && (meltingIntervalKelvin <= 1.0e-4);
    const float effectiveHeatCapacityScale0 = (latentTemperatureEquivalent <= 0.0)
        ? 1.0
        : ((currentEnthalpy <= enthalpySolidus)
               ? solidHeatCapacityRatio
               : ((startsInMush && meltingIntervalKelvin > 1.0e-4)
                      ? (mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin)
                      : 1.0));
    const float initialEffectiveCoolingRate = baseCoolingRate / effectiveHeatCapacityScale0;
    const float initialStiffness = startsInIsothermalPlateau
        ? 0.0
        : ((4.0 * initialEffectiveCoolingRate) *
           ((startTemperatureKelvin * startTemperatureKelvin) * startTemperatureKelvin) * deltaSeconds);
    const float stiffnessReferenceTemperatureKelvin = max(startTemperatureKelvin, equilibriumTemperatureKelvin);
    const float stiffnessBound = startsInIsothermalPlateau
        ? 0.0
        : ((4.0 * initialEffectiveCoolingRate) *
           ((stiffnessReferenceTemperatureKelvin * stiffnessReferenceTemperatureKelvin) *
            stiffnessReferenceTemperatureKelvin) *
           deltaSeconds);
    const bool staysInsideRegime = (latentTemperatureEquivalent <= 0.0) ||
        (currentEnthalpy > enthalpyLiquidus + abs(linearDeltaEnthalpy)) ||
        (currentEnthalpy < enthalpySolidus - abs(linearDeltaEnthalpy)) ||
        (startsInMush &&
         currentEnthalpy + linearDeltaEnthalpy > enthalpySolidus &&
         currentEnthalpy + linearDeltaEnthalpy < enthalpyLiquidus);
    if (abs(linearDeltaEnthalpy) <=
            1.0e-3 * stiffnessReferenceTemperatureKelvin * min(effectiveHeatCapacityScale0, 1.0) &&
        stiffnessBound < 1.0e-3 && staysInsideRegime) {
        netDeltaEnthalpyOut = totalNetDeltaEnthalpy + linearDeltaEnthalpy * (1.0 - 0.5 * initialStiffness);
        absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
        radiatedEnthalpyOut = absorbedSolarEnthalpy - netDeltaEnthalpyOut;
        return;
    }

    float remainingSeconds = deltaSeconds;
    bool hasFinalSinglePhaseStep = false;
    float finalRegimeTemperatureKelvin = startTemperatureKelvin;
    float finalRegimeCoolingRate = baseCoolingRate;
    float finalRegimeEnthalpyScale = 1.0;

    if (latentTemperatureEquivalent <= 0.0) {
        hasFinalSinglePhaseStep = true;
        finalRegimeTemperatureKelvin = currentEnthalpy;
        finalRegimeCoolingRate = baseCoolingRate;
        finalRegimeEnthalpyScale = 1.0;
    } else if (startTemperatureKelvin > equilibriumTemperatureKelvin) {
        if (currentEnthalpy > enthalpyLiquidus && remainingSeconds > 0.0) {
            const float liquidTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
            const float timeToLiquidus = computeTimeToReachRadiativeTemperatureGpu(
                liquidTemperatureKelvin, liquidusTemperatureKelvin, equilibriumTemperatureKelvin, baseCoolingRate
            );
            if (remainingSeconds >= timeToLiquidus) {
                totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                currentEnthalpy = enthalpyLiquidus;
                remainingSeconds -= timeToLiquidus;
            } else {
                hasFinalSinglePhaseStep = true;
                finalRegimeTemperatureKelvin = liquidTemperatureKelvin;
                finalRegimeCoolingRate = baseCoolingRate;
                finalRegimeEnthalpyScale = 1.0;
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy > enthalpySolidus && currentEnthalpy <= enthalpyLiquidus &&
            remainingSeconds > 0.0) {
            if (meltingIntervalKelvin <= 1.0e-4) {
                const float netOutgoingFlux =
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        thermalEmissivity, solidusTemperatureKelvin, clampedSpaceTemperatureKelvin
                    ) -
                    solarFluxWattsPerSquareMeter;
                if (netOutgoingFlux > 0.0) {
                    const float enthalpyRate =
                        netOutgoingFlux * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
                    const float timeToSolidus = (currentEnthalpy - enthalpySolidus) / enthalpyRate;
                    if (remainingSeconds >= timeToSolidus) {
                        totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                        currentEnthalpy = enthalpySolidus;
                        remainingSeconds -= timeToSolidus;
                    } else {
                        totalNetDeltaEnthalpy -= enthalpyRate * remainingSeconds;
                        remainingSeconds = 0.0;
                    }
                } else {
                    remainingSeconds = 0.0;
                }
            } else {
                const float effectiveHeatCapacityScale =
                    mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin;
                const float mushTemperatureKelvin =
                    solidusTemperatureKelvin +
                    ((currentEnthalpy - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) *
                        meltingIntervalKelvin;
                const float timeToSolidus = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperatureKelvin,
                    solidusTemperatureKelvin,
                    equilibriumTemperatureKelvin,
                    baseCoolingRate / effectiveHeatCapacityScale
                );
                if (remainingSeconds >= timeToSolidus) {
                    totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                    currentEnthalpy = enthalpySolidus;
                    remainingSeconds -= timeToSolidus;
                } else {
                    hasFinalSinglePhaseStep = true;
                    finalRegimeTemperatureKelvin = mushTemperatureKelvin;
                    finalRegimeCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
                    finalRegimeEnthalpyScale = effectiveHeatCapacityScale;
                }
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy <= enthalpySolidus && remainingSeconds > 0.0) {
            hasFinalSinglePhaseStep = true;
            finalRegimeTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
            finalRegimeCoolingRate = baseCoolingRate / solidHeatCapacityRatio;
            finalRegimeEnthalpyScale = solidHeatCapacityRatio;
        }
    } else if (startTemperatureKelvin < equilibriumTemperatureKelvin) {
        if (currentEnthalpy < enthalpySolidus && remainingSeconds > 0.0) {
            const float solidTemperatureKelvin = currentEnthalpy / solidHeatCapacityRatio;
            const float timeToSolidus = computeTimeToReachRadiativeTemperatureGpu(
                solidTemperatureKelvin,
                solidusTemperatureKelvin,
                equilibriumTemperatureKelvin,
                baseCoolingRate / solidHeatCapacityRatio
            );
            if (remainingSeconds >= timeToSolidus) {
                totalNetDeltaEnthalpy += (enthalpySolidus - currentEnthalpy);
                currentEnthalpy = enthalpySolidus;
                remainingSeconds -= timeToSolidus;
            } else {
                hasFinalSinglePhaseStep = true;
                finalRegimeTemperatureKelvin = solidTemperatureKelvin;
                finalRegimeCoolingRate = baseCoolingRate / solidHeatCapacityRatio;
                finalRegimeEnthalpyScale = solidHeatCapacityRatio;
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy >= enthalpySolidus && currentEnthalpy < enthalpyLiquidus &&
            remainingSeconds > 0.0) {
            if (meltingIntervalKelvin <= 1.0e-4) {
                const float netIncomingFlux =
                    solarFluxWattsPerSquareMeter -
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        thermalEmissivity, solidusTemperatureKelvin, clampedSpaceTemperatureKelvin
                    );
                if (netIncomingFlux > 0.0) {
                    const float enthalpyRate =
                        netIncomingFlux * inverseVolumetricHeatCapacity / thermalLayerDepthMeters;
                    const float timeToLiquidus = (enthalpyLiquidus - currentEnthalpy) / enthalpyRate;
                    if (remainingSeconds >= timeToLiquidus) {
                        totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                        currentEnthalpy = enthalpyLiquidus;
                        remainingSeconds -= timeToLiquidus;
                    } else {
                        totalNetDeltaEnthalpy += enthalpyRate * remainingSeconds;
                        remainingSeconds = 0.0;
                    }
                } else {
                    remainingSeconds = 0.0;
                }
            } else {
                const float effectiveHeatCapacityScale =
                    mushSensibleHeatCapacityRatio + latentTemperatureEquivalent / meltingIntervalKelvin;
                const float mushTemperatureKelvin =
                    solidusTemperatureKelvin +
                    ((currentEnthalpy - enthalpySolidus) / (enthalpyLiquidus - enthalpySolidus)) *
                        meltingIntervalKelvin;
                const float timeToLiquidus = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperatureKelvin,
                    liquidusTemperatureKelvin,
                    equilibriumTemperatureKelvin,
                    baseCoolingRate / effectiveHeatCapacityScale
                );
                if (remainingSeconds >= timeToLiquidus) {
                    totalNetDeltaEnthalpy += (enthalpyLiquidus - currentEnthalpy);
                    currentEnthalpy = enthalpyLiquidus;
                    remainingSeconds -= timeToLiquidus;
                } else {
                    hasFinalSinglePhaseStep = true;
                    finalRegimeTemperatureKelvin = mushTemperatureKelvin;
                    finalRegimeCoolingRate = baseCoolingRate / effectiveHeatCapacityScale;
                    finalRegimeEnthalpyScale = effectiveHeatCapacityScale;
                }
            }
        }
        if (!hasFinalSinglePhaseStep && currentEnthalpy >= enthalpyLiquidus && remainingSeconds > 0.0) {
            hasFinalSinglePhaseStep = true;
            finalRegimeTemperatureKelvin = currentEnthalpy - liquidEnthalpyOffset;
            finalRegimeCoolingRate = baseCoolingRate;
            finalRegimeEnthalpyScale = 1.0;
        }
    }

    // Single call site avoids 7x inlining of the nonlinear radiative solver across Metal/DXIL backends (#133 Pass 2).
    if (hasFinalSinglePhaseStep && remainingSeconds > 0.0) {
        const float finalTemperatureDeltaKelvin = computeSinglePhaseRadiativeTemperatureDeltaKelvinGpu(
            finalRegimeTemperatureKelvin,
            equilibriumTemperatureKelvin,
            finalRegimeCoolingRate,
            remainingSeconds
        );
        totalNetDeltaEnthalpy += finalTemperatureDeltaKelvin * finalRegimeEnthalpyScale;
    }

    netDeltaEnthalpyOut = totalNetDeltaEnthalpy;
    absorbedSolarEnthalpyOut = absorbedSolarEnthalpy;
    radiatedEnthalpyOut = absorbedSolarEnthalpy - totalNetDeltaEnthalpy;
}

// Phase-coupled analytical net radiative balance (Budyko 1969 ice-albedo feedback, #83; phase-coupled thermal emissivity, #118):
// splits the step exactly at theta_lockup whenever freezing or melting crosses an optical albedo or emissivity change.
void computePhaseCoupledRadiativeBalanceGpu(
    float initialTheta,
    GpuMaterialParameters thermoMaterial,
    GpuMaterialParameters opticalMaterialWithoutPhaseTransition,
    float thermalLayerDepthMeters,
    float incidentSolarFluxWattsPerSquareMeter,
    float liquidSurfaceAlbedo,
    float solidSurfaceAlbedo,
    float liquidThermalEmissivity,
    float solidThermalEmissivity,
    bool applyLongwaveExchange,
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
    const float rawSolidRatio = thermoMaterial.phaseThermalAndOptical.x;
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
        : computeSurfaceSolarAlbedoGpu(opticalMaterialWithoutPhaseTransition);
    const float startEmissivity = applyLongwaveExchange
        ? (hasPhaseTransition
               ? (startsLocked ? solidThermalEmissivity : liquidThermalEmissivity)
               : opticalMaterialWithoutPhaseTransition.opticalSurfaceAndEmission.w)
        : 0.0;
    const float flux1 = clamp(1.0 - startAlbedo, 0.0, 1.0) * incidentFlux;
    const bool hasAlbedoTransition = (incidentFlux > 0.0) && (abs(liquidSurfaceAlbedo - solidSurfaceAlbedo) > 1.0e-5);
    const bool hasEmissivityTransition =
        applyLongwaveExchange && abs(liquidThermalEmissivity - solidThermalEmissivity) > 1.0e-5;

    float segmentInitialEnthalpy = initialTheta;
    float segmentThermalEmissivity = startEmissivity;
    float segmentAbsorbedSolarFlux = flux1;
    float segmentDurationSeconds = deltaSeconds;
    float prefixNetDeltaEnthalpy = 0.0;
    float prefixAbsorbedSolarEnthalpy = 0.0;
    bool runSegmentBalance = true;

    if (deltaSeconds > 0.0 && invVolHeatCap > 0.0 && thermalLayerDepthMeters > 0.0 &&
        hasPhaseTransition && (hasAlbedoTransition || hasEmissivityTransition)) {
        const float clampedSpaceTemperatureKelvin = max(spaceTemperatureKelvin, 0.0);
        const float baseRate =
            (startEmissivity * kStefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * invVolHeatCap) /
            thermalLayerDepthMeters;
        const float initialEquilibriumTemperatureKelvin = computeRadiativeEquilibriumTemperatureKelvinGpu(
            clampedSpaceTemperatureKelvin,
            flux1,
            startEmissivity
        );
        const float theta0 = max(initialTheta, 0.0);

        float timeToLockup = 1.0e38;
        if (startEmissivity <= 0.0) {
            if (startsLocked && flux1 > 0.0) {
                const float absorbedEnthalpyRate = flux1 * invVolHeatCap / thermalLayerDepthMeters;
                timeToLockup = (enthalpyLockup - theta0) / absorbedEnthalpyRate;
            }
        } else if (!startsLocked && theta0 > enthalpyLockup) {
            if (meltingInterval <= 1.0e-4) {
                const float netOut =
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        startEmissivity, solidus, clampedSpaceTemperatureKelvin
                    ) -
                    flux1;
                if (netOut > 0.0) {
                    float timeInLiquid = 0.0;
                    if (theta0 > enthalpyLiquidus) {
                        timeInLiquid = computeTimeToReachRadiativeTemperatureGpu(
                            theta0 - liquidEnthalpyOffset, liquidus, initialEquilibriumTemperatureKelvin, baseRate
                        );
                    }
                    const float timeInMush =
                        (min(theta0, enthalpyLiquidus) - enthalpyLockup) /
                        (netOut * invVolHeatCap / thermalLayerDepthMeters);
                    timeToLockup = timeInLiquid + timeInMush;
                }
            } else if (initialEquilibriumTemperatureKelvin < lockupTemperature) {
                float timeInLiquid = 0.0;
                if (theta0 > enthalpyLiquidus) {
                    timeInLiquid = computeTimeToReachRadiativeTemperatureGpu(
                        theta0 - liquidEnthalpyOffset, liquidus, initialEquilibriumTemperatureKelvin, baseRate
                    );
                }
                const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                const float mushTemperature = (theta0 >= enthalpyLiquidus)
                    ? liquidus
                    : (solidus +
                       ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                           meltingInterval);
                const float timeInMush = computeTimeToReachRadiativeTemperatureGpu(
                    mushTemperature, lockupTemperature, initialEquilibriumTemperatureKelvin, baseRate / effectiveScale
                );
                timeToLockup = timeInLiquid + timeInMush;
            }
        } else if (startsLocked && theta0 <= enthalpyLockup) {
            if (meltingInterval <= 1.0e-4) {
                const float netIn =
                    flux1 -
                    computeOutgoingRadiativeFluxWattsPerSquareMeter(
                        startEmissivity, solidus, clampedSpaceTemperatureKelvin
                    );
                if (netIn > 0.0) {
                    float timeInSolid = 0.0;
                    if (theta0 < enthalpySolidus) {
                        timeInSolid = computeTimeToReachRadiativeTemperatureGpu(
                            theta0 / solidHeatCapacityRatio,
                            solidus,
                            initialEquilibriumTemperatureKelvin,
                            baseRate / solidHeatCapacityRatio
                        );
                    }
                    const float timeInMush = (theta0 >= enthalpyLockup)
                        ? 0.0
                        : ((enthalpyLockup - max(theta0, enthalpySolidus)) /
                           (netIn * invVolHeatCap / thermalLayerDepthMeters));
                    timeToLockup = timeInSolid + timeInMush;
                }
            } else if (initialEquilibriumTemperatureKelvin > lockupTemperature) {
                float timeInSolid = 0.0;
                if (theta0 < enthalpySolidus) {
                    timeInSolid = computeTimeToReachRadiativeTemperatureGpu(
                        theta0 / solidHeatCapacityRatio,
                        solidus,
                        initialEquilibriumTemperatureKelvin,
                        baseRate / solidHeatCapacityRatio
                    );
                }
                const float effectiveScale = mushSensibleHeatCapacityRatio + latentTemp / meltingInterval;
                const float mushTemperature = (theta0 <= enthalpySolidus)
                    ? solidus
                    : (solidus +
                       ((theta0 - enthalpySolidus) / max(enthalpyLiquidus - enthalpySolidus, 1.0e-6)) *
                           meltingInterval);
                const float timeInMush = (theta0 >= enthalpyLockup || mushTemperature >= lockupTemperature)
                    ? 0.0
                    : computeTimeToReachRadiativeTemperatureGpu(
                          mushTemperature,
                          lockupTemperature,
                          initialEquilibriumTemperatureKelvin,
                          baseRate / effectiveScale
                      );
                timeToLockup = timeInSolid + timeInMush;
            }
        }

        if (timeToLockup < deltaSeconds) {
            const float clampedCross = clamp(timeToLockup, 0.0, deltaSeconds);
            const float absorbed1 = (flux1 * invVolHeatCap / thermalLayerDepthMeters) * clampedCross;
            const float delta1 = enthalpyLockup - initialTheta;
            const float remainingSeconds = deltaSeconds - clampedCross;
            const float switchedAlbedo = startsLocked ? liquidSurfaceAlbedo : solidSurfaceAlbedo;
            const float switchedEmissivity = applyLongwaveExchange
                ? (startsLocked ? liquidThermalEmissivity : solidThermalEmissivity)
                : 0.0;
            const float flux2 = clamp(1.0 - switchedAlbedo, 0.0, 1.0) * incidentFlux;
            const float lockupOutFlux = computeOutgoingRadiativeFluxWattsPerSquareMeter(
                switchedEmissivity, lockupTemperature, clampedSpaceTemperatureKelvin
            );
            const bool continuesPastLockup =
                (!startsLocked && flux2 < lockupOutFlux) || (startsLocked && flux2 > lockupOutFlux);

            if (continuesPastLockup && remainingSeconds > 0.0) {
                prefixNetDeltaEnthalpy = delta1;
                prefixAbsorbedSolarEnthalpy = absorbed1;
                segmentInitialEnthalpy = enthalpyLockup;
                segmentThermalEmissivity = switchedEmissivity;
                segmentAbsorbedSolarFlux = flux2;
                segmentDurationSeconds = remainingSeconds;
            } else {
                const float equilibriumEnthalpyFlux =
                    (lockupOutFlux * invVolHeatCap / thermalLayerDepthMeters) * remainingSeconds;
                netDeltaThetaOut = delta1;
                absorbedSolarThetaOut = absorbed1 + equilibriumEnthalpyFlux;
                radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
                runSegmentBalance = false;
            }
        }
    }

    // Single call site avoids 3x inlining of computeNetRadiativeBalanceEnthalpyGpu across Metal/DXIL (#133 Pass 2).
    if (runSegmentBalance) {
        float segmentNetDeltaEnthalpy = 0.0;
        float segmentAbsorbedSolarEnthalpy = 0.0;
        float segmentRadiatedEnthalpy = 0.0;
        computeNetRadiativeBalanceEnthalpyGpu(
            segmentInitialEnthalpy,
            thermoMaterial,
            segmentThermalEmissivity,
            thermalLayerDepthMeters,
            segmentAbsorbedSolarFlux,
            spaceTemperatureKelvin,
            segmentDurationSeconds,
            segmentNetDeltaEnthalpy,
            segmentAbsorbedSolarEnthalpy,
            segmentRadiatedEnthalpy
        );
        netDeltaThetaOut = prefixNetDeltaEnthalpy + segmentNetDeltaEnthalpy;
        absorbedSolarThetaOut = prefixAbsorbedSolarEnthalpy + segmentAbsorbedSolarEnthalpy;
        radiatedThetaOut = absorbedSolarThetaOut - netDeltaThetaOut;
    }
}

// Applies exact symmetric 48-bit double-single updates to H, R, and S:
//   (H_hi, H_lo) += appliedNetDeltaH,  (S_hi, S_lo) += appliedSolarH,  (R_hi, R_lo) += appliedRadiatedH
// preserving H + R - S == H_0 to full 48-bit precision across 60 Hz steps and +10y jumps.
// Returns the shortwave heat credited to the column, in depth-temperature units.
float applyDoubleSingleNetRadiativeBalance(
    inout float enthalpyHigh,
    inout float enthalpyLow,
    inout float radiatedHigh,
    inout float radiatedLow,
    inout float solarHigh,
    inout float solarLow,
    float minimumEnthalpy,
    float maximumEnthalpy,
    float requestedNetDeltaEnthalpy,
    float absorbedSolarEnthalpy,
    bool applyLongwaveExchange
) {
    const float maxDropAvailable = max(0.0, (enthalpyHigh - minimumEnthalpy) + enthalpyLow);
    const float maxGainAvailable = max(0.0, (maximumEnthalpy - enthalpyHigh) - enthalpyLow);
    const float appliedNetDelta = clamp(requestedNetDeltaEnthalpy, -maxDropAvailable, maxGainAvailable);

    if (!applyLongwaveExchange) {
        // Only heat accepted by the column counts as absorption at the configured enthalpy cap.
        // There is no longwave exchange to book the difference against.
        if (appliedNetDelta != 0.0) {
            addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedNetDelta);
            addDoubleSingleFastMathSafe(solarHigh, solarLow, appliedNetDelta);
        }
        return appliedNetDelta;
    }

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
    return absorbedSolarEnthalpy;
}
