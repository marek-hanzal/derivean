#pragma once

#include "space-sky/SolarPhotosphere.slang"

static const float solarGlarePi = 3.14159265358979323846;

struct DisplayedSolarVisibility {
    float lunarVisibleFraction;
    float horizonVisibleFraction;
    float combinedVisibleFraction;
    float horizonPeekFactor;
    float3 opticalGlareCenterDirection;
};

struct DisplayedLunarSolarOcclusion {
    float visibleFraction;
    float crescentCentroidShiftSolarRadii;
};

// Signed elevation angle of the Sun center above the curved spherical planetary limb or horizon.
// Uses (observerDistance - planetRadius) directly so float32 precision stays exact from 1 m altitude to orbit.
float evaluateSunHeightAbovePlanetLimbRadians(float3 observerFromPlanetCenter, float planetRadius,
    float3 sunDirection) {
    if (planetRadius <= 0.0) {
        return solarGlarePi;
    }
    const float observerDistance = length(observerFromPlanetCenter);
    if (observerDistance <= 0.0) {
        return solarGlarePi;
    }
    const float3 radialUp = observerFromPlanetCenter / observerDistance;
    const float sunElevationRadians = asin(clamp(dot(radialUp, sunDirection), -1.0, 1.0));
    const float altitudeAboveSurface = max(0.0, observerDistance - planetRadius);
    const float horizonDipSine = clamp(
        sqrt(altitudeAboveSurface * (observerDistance + planetRadius)) / observerDistance, 0.0, 1.0);
    return sunElevationRadians + asin(horizonDipSine);
}

DisplayedLunarSolarOcclusion evaluateDisplayedLunarSolarOcclusion(SpaceSkyLayout layout, float displaySolarRadiusRadians) {
    DisplayedLunarSolarOcclusion occlusion = {};
    if (displaySolarRadiusRadians <= 0.0 || layout.solarDiscAndEclipseModes.y > 0.5) {
        return occlusion;
    }
    const float displayLunarRadiusRadians = layout.moonDirectionAndAngularRadius.w;
    if (displayLunarRadiusRadians <= 0.0) {
        occlusion.visibleFraction = 1.0;
        return occlusion;
    }
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
    const float centerSeparationRadians = atan2(
        length(cross(sunDirection, moonDirection)), dot(sunDirection, moonDirection));
    if (centerSeparationRadians >= displaySolarRadiusRadians + displayLunarRadiusRadians) {
        occlusion.visibleFraction = 1.0;
        return occlusion;
    }
    if (displayLunarRadiusRadians >= centerSeparationRadians + displaySolarRadiusRadians) {
        return occlusion;
    }
    const float scaledLunarRadius = displayLunarRadiusRadians / displaySolarRadiusRadians;
    const float scaledSeparation = centerSeparationRadians / displaySolarRadiusRadians;
    if (displaySolarRadiusRadians >= centerSeparationRadians + displayLunarRadiusRadians) {
        occlusion.visibleFraction = saturate(1.0 - scaledLunarRadius * scaledLunarRadius);
        occlusion.crescentCentroidShiftSolarRadii = clamp(
            (scaledSeparation * scaledLunarRadius * scaledLunarRadius) / max(occlusion.visibleFraction, 1.0e-4),
            0.0, 0.98);
        return occlusion;
    }
    const float solarChord = 0.5 * (scaledSeparation +
        (1.0 - scaledLunarRadius * scaledLunarRadius) / scaledSeparation);
    const float lunarSegmentArea = circularSegmentArea(scaledLunarRadius, scaledSeparation - solarChord);
    const float coveredArea = circularSegmentArea(1.0, solarChord) + lunarSegmentArea;
    occlusion.visibleFraction = saturate(1.0 - coveredArea / solarGlarePi);
    // Exact centroid moment of the exposed solar crescent away from the lunar center:
    // the opposite +/- (2/3) * chordHalfWidth^3 segment moments cancel identically, leaving s * A_moonSegment.
    if (occlusion.visibleFraction <= 1.0e-4) {
        occlusion.crescentCentroidShiftSolarRadii = 0.98;
    } else {
        occlusion.crescentCentroidShiftSolarRadii = clamp(
            (scaledSeparation * lunarSegmentArea) / (solarGlarePi * occlusion.visibleFraction), 0.0, 0.98);
    }
    return occlusion;
}

DisplayedSolarVisibility evaluateDisplayedSolarVisibility(SpaceSkyLayout layout, float sunHeightAboveHorizonRadians,
    float3 horizonUpDirection = float3(0.0)) {
    DisplayedSolarVisibility visibility = {};
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    visibility.opticalGlareCenterDirection = sunDirection;
    const float displaySolarRadiusRadians = asin(clamp(layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
    if (displaySolarRadiusRadians <= 0.0) {
        return visibility;
    }
    const DisplayedLunarSolarOcclusion lunarOcclusion =
        evaluateDisplayedLunarSolarOcclusion(layout, displaySolarRadiusRadians);
    visibility.lunarVisibleFraction = lunarOcclusion.visibleFraction;

    float horizonShiftSolarRadii = 0.0;
    if (sunHeightAboveHorizonRadians >= displaySolarRadiusRadians) {
        visibility.horizonVisibleFraction = 1.0;
    } else if (sunHeightAboveHorizonRadians <= -displaySolarRadiusRadians) {
        visibility.horizonVisibleFraction = 0.0;
        horizonShiftSolarRadii = 0.98;
    } else {
        const float minimumSolarHeight = clamp(-sunHeightAboveHorizonRadians / displaySolarRadiusRadians, -1.0, 1.0);
        const float visibleSegmentArea = circularSegmentArea(1.0, minimumSolarHeight);
        visibility.horizonVisibleFraction = saturate(visibleSegmentArea / solarGlarePi);
        if (visibility.horizonVisibleFraction <= 1.0e-4) {
            horizonShiftSolarRadii = 0.98;
        } else {
            const float chordHalfWidth = sqrt(max(0.0, 1.0 - minimumSolarHeight * minimumSolarHeight));
            const float exposedMoment = (2.0 / 3.0) * chordHalfWidth * chordHalfWidth * chordHalfWidth;
            horizonShiftSolarRadii = clamp(exposedMoment / visibleSegmentArea, 0.0, 0.98);
        }
    }
    visibility.combinedVisibleFraction = visibility.lunarVisibleFraction * visibility.horizonVisibleFraction;
    visibility.horizonPeekFactor = visibility.lunarVisibleFraction * smoothstep(
        -4.5 * displaySolarRadiusRadians, 0.25 * displaySolarRadiusRadians, sunHeightAboveHorizonRadians);

    // Anchor optical glare to the exposed sunlit crescent centroid during partial lunar or horizon occultation.
    float3 centroidTangentRadians = float3(0.0);
    if (lunarOcclusion.crescentCentroidShiftSolarRadii > 0.0) {
        const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
        const float3 awayFromMoon = sunDirection - moonDirection * dot(sunDirection, moonDirection);
        const float awayLength = length(awayFromMoon);
        if (awayLength > 1.0e-6) {
            centroidTangentRadians += (awayFromMoon / awayLength) *
                (lunarOcclusion.crescentCentroidShiftSolarRadii * displaySolarRadiusRadians);
        }
    }
    if (horizonShiftSolarRadii > 0.0 && any(horizonUpDirection != 0.0)) {
        const float3 horizonTangentUp = horizonUpDirection - sunDirection * dot(horizonUpDirection, sunDirection);
        const float horizonTangentLength = length(horizonTangentUp);
        if (horizonTangentLength > 1.0e-6) {
            centroidTangentRadians += (horizonTangentUp / horizonTangentLength) *
                (horizonShiftSolarRadii * displaySolarRadiusRadians);
        }
    }
    const float centroidOffsetRadians = length(centroidTangentRadians);
    if (centroidOffsetRadians > 1.0e-7) {
        const float clampedOffsetRadians = min(centroidOffsetRadians, 0.98 * displaySolarRadiusRadians);
        visibility.opticalGlareCenterDirection = normalize(
            sunDirection * cos(clampedOffsetRadians) +
            (centroidTangentRadians / centroidOffsetRadians) * sin(clampedOffsetRadians));
    }
    return visibility;
}

float evaluateDiamondRingBurst(float3 direction, float displaySolarRadiusRadians, SpaceSkyLayout layout,
    DisplayedSolarVisibility visibility) {
    if (visibility.lunarVisibleFraction <= 0.0003 || visibility.lunarVisibleFraction >= 0.12 ||
        visibility.horizonVisibleFraction <= 0.0) {
        return 0.0;
    }
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
    const float3 offsetFromMoon = sunDirection - moonDirection * dot(sunDirection, moonDirection);
    const float offsetLength = length(offsetFromMoon);
    if (offsetLength <= 1.0e-6) {
        return 0.0;
    }
    const float3 exposedRimDirection = normalize(
        sunDirection * cos(displaySolarRadiusRadians) +
        (offsetFromMoon / offsetLength) * sin(displaySolarRadiusRadians));
    const float beadAngleRadians = atan2(
        length(cross(direction, exposedRimDirection)), dot(direction, exposedRimDirection));
    const float diamondWindow = smoothstep(0.0003, 0.015, visibility.lunarVisibleFraction) *
        (1.0 - smoothstep(0.025, 0.12, visibility.lunarVisibleFraction));
    const float beadGlow = 1.0 / pow(1.0 + beadAngleRadians / (0.85 * displaySolarRadiusRadians), 2.4);
    return 4.8 * diamondWindow * visibility.horizonVisibleFraction * beadGlow;
}

// Physical CIE optical disability glare / aureole scattering and delicate core diffraction veil
// (Spencer et al. 1995; CIE 146:2002, see docs/credits.md).
float3 evaluateSolarOpticalGlare(float3 direction, float foregroundOccluderCoverage, SpaceSkyLayout layout,
    DisplayedSolarVisibility visibility) {
    const float irradianceScale = layout.sunDirectionAndIrradianceScale.w;
    const float displaySolarRadiusRadians = asin(clamp(layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
    const float clampedOccluderCoverage = saturate(foregroundOccluderCoverage);
    const float skyHorizonPeek = visibility.horizonPeekFactor * (1.0 - clampedOccluderCoverage);
    if (irradianceScale <= 0.0 || displaySolarRadiusRadians <= 0.0 || visibility.lunarVisibleFraction <= 0.0 ||
        (visibility.combinedVisibleFraction <= 0.0 && skyHorizonPeek <= 0.0)) {
        return float3(0.0);
    }

    const float3 glareCenterDirection = visibility.opticalGlareCenterDirection;
    const float angleRadians = atan2(
        length(cross(direction, glareCenterDirection)), dot(direction, glareCenterDirection));
    static const float haloCutoffRadians = 0.21816616; // 12.5 degrees (perceptually fades to black by ~10-12 deg).
    if (angleRadians >= haloCutoffRadians) {
        return float3(0.0);
    }

    // Continuous smooth core regularization right through angle = 0 eliminates any inner circular cutout
    // discontinuity across both the solar limb and foreground occluders during partial eclipses.
    const float coreRegularizationRadians = 0.85 * displaySolarRadiusRadians;
    const float smoothAngleRadians = sqrt(angleRadians * angleRadians +
        coreRegularizationRadians * coreRegularizationRadians);
    const float effectiveEdgeAngleRadians = max(0.0, smoothAngleRadians - coreRegularizationRadians);
    // Concave-up (1 - u^2)^2 feather keeps perceptual sRGB falloff smoothly decelerating with zero outer spotlight edge.
    const float normalizedHaloAngle = angleRadians / haloCutoffRadians;
    const float remainingHaloFraction = saturate(1.0 - normalizedHaloAngle * normalizedHaloAngle);
    const float haloWindow = remainingHaloFraction * remainingHaloFraction;
    const float visibleDiscWeight = pow(saturate(visibility.combinedVisibleFraction), 0.85);

    // 1. Inner intense dazzling white-gold aureole anchored to the visible solar crescent centroid.
    const float innerAureole = 3.0 * visibleDiscWeight * haloWindow /
        pow(1.0 + effectiveEdgeAngleRadians / (0.65 * displaySolarRadiusRadians), 2.40);

    // 2. Wide warm golden-cream physical CIE scattering halo tightening cleanly to zero around 10-12 degrees,
    // smoothly peeking over a dark planetary horizon at twilight when unoccluded by the Moon.
    const float haloWeight = lerp(0.32 * skyHorizonPeek, 1.0, visibility.combinedVisibleFraction) *
        visibility.lunarVisibleFraction;
    const float wideHalo = 0.42 * haloWeight * haloWindow /
        (1.0 + pow(smoothAngleRadians / 0.040, 2.35));

    // 3. Ultra-delicate crisp astrophysical diffraction veil near the core (view-independent tangent basis).
    const float3 referenceAxis = abs(glareCenterDirection.y) < 0.9 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    const float3 tangentAxisX = normalize(cross(referenceAxis, glareCenterDirection));
    const float3 tangentAxisY = cross(glareCenterDirection, tangentAxisX);
    const float azimuthRadians = atan2(dot(direction, tangentAxisY), dot(direction, tangentAxisX));
    const float harmonicVeil = saturate(
        0.50 +
        0.24 * cos(azimuthRadians * 6.0 + 0.35) +
        0.16 * cos(azimuthRadians * 10.0 - 0.80) +
        0.12 * cos(azimuthRadians * 14.0 + 1.45) +
        0.08 * cos(azimuthRadians * 22.0 - 0.25));
    const float centerSingularityRadius = 0.25 * displaySolarRadiusRadians;
    const float centerSingularitySuppression = (angleRadians * angleRadians) /
        (angleRadians * angleRadians + centerSingularityRadius * centerSingularityRadius);
    const float diffractionRadial = exp(-effectiveEdgeAngleRadians / (2.5 * displaySolarRadiusRadians)) /
        (1.0 + effectiveEdgeAngleRadians / (0.95 * displaySolarRadiusRadians));
    const float diffractionVeil = 0.38 * pow(harmonicVeil, 3.2) * diffractionRadial *
        centerSingularitySuppression * visibleDiscWeight * haloWindow;

    // 4. Localized fiery diamond ring when the Moon covers ~88%-99.97% of the solar disc.
    const float diamondRing = evaluateDiamondRingBurst(direction, displaySolarRadiusRadians, layout, visibility) *
        haloWindow;

    const float3 solarChromaticity = extractSolarChromaticity(layout.solarOptics);
    const float3 innerTint = solarChromaticity * float3(1.08, 0.92, 0.64);
    const float3 wideTint = solarChromaticity * float3(1.16, 0.84, 0.42);
    const float3 diamondTint = solarChromaticity * float3(1.12, 0.98, 0.78);
    // Keep foreground lunar and planetary silhouettes crisp while allowing silky continuous optical veiling glare.
    const float foregroundTransmission = lerp(1.0, 0.08, clampedOccluderCoverage);
    const float diamondForegroundTransmission = lerp(1.0, 0.16, clampedOccluderCoverage);
    return (innerTint * (innerAureole + diffractionVeil) + wideTint * wideHalo) *
        (irradianceScale * foregroundTransmission) +
        diamondTint * (diamondRing * irradianceScale * diamondForegroundTransmission);
}
