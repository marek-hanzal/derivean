#pragma once

#include "space-sky/SolarPhotosphere.slang"

static const float solarGlarePi = 3.14159265358979323846;

struct DisplayedSolarVisibility {
    float lunarVisibleFraction;
    float horizonVisibleFraction;
    float combinedVisibleFraction;
    float horizonPeekFactor;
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

float evaluateDisplayedLunarSolarVisibility(SpaceSkyLayout layout, float displaySolarRadiusRadians) {
    if (displaySolarRadiusRadians <= 0.0 || layout.solarDiscAndEclipseModes.y > 0.5) {
        return 0.0;
    }
    const float displayLunarRadiusRadians = layout.moonDirectionAndAngularRadius.w;
    if (displayLunarRadiusRadians <= 0.0) {
        return 1.0;
    }
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float3 moonDirection = layout.moonDirectionAndAngularRadius.xyz;
    const float centerSeparationRadians = atan2(
        length(cross(sunDirection, moonDirection)), dot(sunDirection, moonDirection));
    if (centerSeparationRadians >= displaySolarRadiusRadians + displayLunarRadiusRadians) {
        return 1.0;
    }
    if (displayLunarRadiusRadians >= centerSeparationRadians + displaySolarRadiusRadians) {
        return 0.0;
    }
    const float scaledLunarRadius = displayLunarRadiusRadians / displaySolarRadiusRadians;
    if (displaySolarRadiusRadians >= centerSeparationRadians + displayLunarRadiusRadians) {
        return saturate(1.0 - scaledLunarRadius * scaledLunarRadius);
    }
    const float scaledSeparation = centerSeparationRadians / displaySolarRadiusRadians;
    const float solarChord = 0.5 * (scaledSeparation +
        (1.0 - scaledLunarRadius * scaledLunarRadius) / scaledSeparation);
    const float coveredArea = circularSegmentArea(1.0, solarChord) +
        circularSegmentArea(scaledLunarRadius, scaledSeparation - solarChord);
    return saturate(1.0 - coveredArea / solarGlarePi);
}

DisplayedSolarVisibility evaluateDisplayedSolarVisibility(SpaceSkyLayout layout, float sunHeightAboveHorizonRadians) {
    DisplayedSolarVisibility visibility = {};
    const float displaySolarRadiusRadians = asin(clamp(layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
    if (displaySolarRadiusRadians <= 0.0) {
        return visibility;
    }
    visibility.lunarVisibleFraction = evaluateDisplayedLunarSolarVisibility(layout, displaySolarRadiusRadians);
    if (sunHeightAboveHorizonRadians >= displaySolarRadiusRadians) {
        visibility.horizonVisibleFraction = 1.0;
    } else if (sunHeightAboveHorizonRadians <= -displaySolarRadiusRadians) {
        visibility.horizonVisibleFraction = 0.0;
    } else {
        const float minimumSolarHeight = clamp(-sunHeightAboveHorizonRadians / displaySolarRadiusRadians, -1.0, 1.0);
        visibility.horizonVisibleFraction = saturate(circularSegmentArea(1.0, minimumSolarHeight) / solarGlarePi);
    }
    visibility.combinedVisibleFraction = visibility.lunarVisibleFraction * visibility.horizonVisibleFraction;
    visibility.horizonPeekFactor = visibility.lunarVisibleFraction * smoothstep(
        -4.5 * displaySolarRadiusRadians, 0.25 * displaySolarRadiusRadians, sunHeightAboveHorizonRadians);
    return visibility;
}

float evaluateDiamondRingBurst(float3 direction, float displaySolarRadiusRadians, SpaceSkyLayout layout,
    DisplayedSolarVisibility visibility) {
    if (visibility.lunarVisibleFraction <= 0.0003 || visibility.lunarVisibleFraction >= 0.09 ||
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
        (1.0 - smoothstep(0.025, 0.09, visibility.lunarVisibleFraction));
    const float beadGlow = 1.0 / pow(1.0 + beadAngleRadians / (0.85 * displaySolarRadiusRadians), 2.4);
    return 4.8 * diamondWindow * visibility.horizonVisibleFraction * beadGlow;
}

// Physical CIE optical disability glare / aureole scattering and delicate core diffraction veil
// (Spencer et al. 1995; CIE 146:2002, see docs/credits.md).
float3 evaluateSolarOpticalGlare(float3 direction, float solarDiscCoverage, float lunarCoverage,
    SpaceSkyLayout layout, DisplayedSolarVisibility visibility) {
    const float irradianceScale = layout.sunDirectionAndIrradianceScale.w;
    const float displaySolarRadiusRadians = asin(clamp(layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
    if (irradianceScale <= 0.0 || displaySolarRadiusRadians <= 0.0 || visibility.lunarVisibleFraction <= 0.0) {
        return float3(0.0);
    }
    const float3 sunDirection = layout.sunDirectionAndIrradianceScale.xyz;
    const float angleRadians = atan2(length(cross(direction, sunDirection)), dot(direction, sunDirection));
    static const float haloFadeStartRadians = 0.27925268; // 16 degrees.
    static const float haloFadeEndRadians = 0.41887902;   // 24 degrees.
    if (angleRadians >= haloFadeEndRadians) {
        return float3(0.0);
    }

    const float edgeAngleRadians = max(0.0, angleRadians - displaySolarRadiusRadians);
    const float outsideSolarDisc = 1.0 - solarDiscCoverage;
    const float visibleDiscWeight = pow(saturate(visibility.combinedVisibleFraction), 0.85);

    // 1. Inner intense dazzling white-gold aureole (~1.0-4.0 solar radii).
    const float innerAureole = 3.0 * visibleDiscWeight * outsideSolarDisc /
        pow(1.0 + edgeAngleRadians / (0.65 * displaySolarRadiusRadians), 2.35);

    // 2. Wide warm golden-cream physical CIE scattering halo (~8-18 degrees),
    // smoothly peeking over a dark planetary horizon at twilight when unoccluded by the Moon.
    const float haloWindow = 1.0 - smoothstep(haloFadeStartRadians, haloFadeEndRadians, angleRadians);
    const float haloWeight = lerp(0.32 * visibility.horizonPeekFactor, 1.0, visibility.combinedVisibleFraction) *
        visibility.lunarVisibleFraction;
    const float wideHalo = 0.42 * haloWeight * haloWindow * lerp(1.0, 0.15, solarDiscCoverage) /
        (1.0 + pow(angleRadians / 0.038, 2.1));

    // 3. Ultra-delicate crisp astrophysical diffraction veil near the core (view-independent tangent basis).
    const float3 referenceAxis = abs(sunDirection.y) < 0.9 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    const float3 tangentAxisX = normalize(cross(referenceAxis, sunDirection));
    const float3 tangentAxisY = cross(sunDirection, tangentAxisX);
    const float azimuthRadians = atan2(dot(direction, tangentAxisY), dot(direction, tangentAxisX));
    const float harmonicVeil = saturate(
        0.50 +
        0.24 * cos(azimuthRadians * 6.0 + 0.35) +
        0.16 * cos(azimuthRadians * 10.0 - 0.80) +
        0.12 * cos(azimuthRadians * 14.0 + 1.45) +
        0.08 * cos(azimuthRadians * 22.0 - 0.25));
    const float diffractionRadial = exp(-edgeAngleRadians / (2.5 * displaySolarRadiusRadians)) /
        (1.0 + edgeAngleRadians / (0.95 * displaySolarRadiusRadians));
    const float diffractionVeil = 0.38 * pow(harmonicVeil, 3.2) * diffractionRadial *
        visibleDiscWeight * outsideSolarDisc;

    // 4. Localized fiery diamond ring when the Moon covers 91%-99.97% of the solar disc.
    const float diamondRing = evaluateDiamondRingBurst(direction, displaySolarRadiusRadians, layout, visibility) *
        outsideSolarDisc;

    const float3 solarChromaticity = extractSolarChromaticity(layout.solarOptics);
    const float3 innerTint = solarChromaticity * float3(1.08, 0.92, 0.64);
    const float3 wideTint = solarChromaticity * float3(1.16, 0.84, 0.42);
    const float3 diamondTint = solarChromaticity * float3(1.12, 0.98, 0.78);
    // Keep foreground lunar silhouette crisp during partial solar eclipses.
    const float lunarForegroundTransmission = lerp(1.0, 0.08, lunarCoverage);
    return (innerTint * (innerAureole + diffractionVeil) + wideTint * wideHalo + diamondTint * diamondRing) *
        (irradianceScale * lunarForegroundTransmission);
}
