// Zero-shimmer 6-tier adaptive Swisstopo topographic contours and datum-anchored hypsometric elevation ramp.
// References: Imhof (1982) Cartographic Relief Presentation (docs/credits.md).
#pragma once

#include "thermal-globe/ThermalGlobeBuffers.slang"

// Evaluates analytical anti-aliased line coverage for a single contour interval with Nyquist cliff de-cluttering.
float evaluateSingleContourTierCoverage(
    float contourElevationMeters, float intervalMeters, float elevationDeltaPerPixel, float halfWidthPixels
) {
    const float distanceMeters = abs(frac(contourElevationMeters / intervalMeters + 0.5) - 0.5) * intervalMeters;
    const float distancePixels = distanceMeters / elevationDeltaPerPixel;
    const float lineCoverage = 1.0 - smoothstep(max(halfWidthPixels - 0.5, 0.0), halfWidthPixels + 0.65, distancePixels);
    const float spacingPixels = intervalMeters / elevationDeltaPerPixel;
    const float nyquistWeight = smoothstep(2.2, 5.5, spacingPixels);
    return lineCoverage * nyquistWeight;
}

// Evaluates C0-continuous 6-tier nested topographic contour opacity in [0, 0.52] anchored to seaLevelReferenceMeters.
// Uses continuous spherical surface derivatives so contour line weights never jump across cube edges or LOD seams.
float evaluateAdaptiveTopographicContourAlpha(
    float elevationMeters, float3 rawSurfaceGradient, float3 rightDirectionStep, float3 downDirectionStep,
    float planetRadiusMeters
) {
    static const float contourIntervalsMeters[6] = {1.0, 5.0, 20.0, 100.0, 500.0, 2000.0};
    const float slopeMagnitude = length(rawSurfaceGradient);
    const float slopeGate = smoothstep(0.0, 0.002, slopeMagnitude);
    if (slopeGate <= 0.0) {
        return 0.0;
    }

    const float contourElevationMeters = elevationMeters - uniforms.tileAtlasDatumAndElevationBounds.x;
    const float derivativeRightMeters = dot(rawSurfaceGradient, rightDirectionStep * planetRadiusMeters);
    const float derivativeDownMeters = dot(rawSurfaceGradient, downDirectionStep * planetRadiusMeters);
    const float elevationDeltaPerPixel =
        max(length(float2(derivativeRightMeters, derivativeDownMeters)), 1.0e-4);
    const float pixelAngleRadians = max(max(length(rightDirectionStep), length(downDirectionStep)), 1.0e-7);
    const float targetIntervalMeters = clamp(pixelAngleRadians * planetRadiusMeters * 0.14, 1.0, 2000.0);

    uint bracketIndex = 0u;
    [unroll]
    for (uint candidateIndex = 0u; candidateIndex < 5u; ++candidateIndex) {
        if (targetIntervalMeters >= contourIntervalsMeters[candidateIndex]) {
            bracketIndex = candidateIndex;
        }
    }
    const float lowerInterval = contourIntervalsMeters[bracketIndex];
    const float upperInterval = contourIntervalsMeters[min(bracketIndex + 1u, 5u)];
    const float logarithmicFraction = upperInterval > lowerInterval
        ? saturate((log2(targetIntervalMeters) - log2(lowerInterval)) / log2(upperInterval / lowerInterval))
        : 0.0;

    float combinedAlpha = 0.0;
    const float fineOpacity = 0.26 * (1.0 - logarithmicFraction);
    if (fineOpacity > 1.0e-4) {
        combinedAlpha = max(
            combinedAlpha,
            fineOpacity * evaluateSingleContourTierCoverage(contourElevationMeters, lowerInterval, elevationDeltaPerPixel, 0.50)
        );
    }

    const float mediumHalfWidth = lerp(0.75, 0.50, logarithmicFraction);
    const float mediumOpacity = lerp(0.42, 0.26, logarithmicFraction);
    combinedAlpha = max(
        combinedAlpha,
        mediumOpacity * evaluateSingleContourTierCoverage(contourElevationMeters, upperInterval, elevationDeltaPerPixel, mediumHalfWidth)
    );

    if (bracketIndex + 2u < 6u) {
        const float indexInterval = contourIntervalsMeters[bracketIndex + 2u];
        const float indexHalfWidth = lerp(0.95, 0.75, logarithmicFraction);
        const float indexOpacity = lerp(0.52, 0.42, logarithmicFraction);
        combinedAlpha = max(
            combinedAlpha,
            indexOpacity * evaluateSingleContourTierCoverage(contourElevationMeters, indexInterval, elevationDeltaPerPixel, indexHalfWidth)
        );
    }
    if (bracketIndex + 3u < 6u && logarithmicFraction > 1.0e-4) {
        const float nextIndexInterval = contourIntervalsMeters[bracketIndex + 3u];
        const float nextIndexOpacity = 0.52 * logarithmicFraction;
        combinedAlpha = max(
            combinedAlpha,
            nextIndexOpacity * evaluateSingleContourTierCoverage(contourElevationMeters, nextIndexInterval, elevationDeltaPerPixel, 0.95)
        );
    }
    return combinedAlpha * slopeGate;
}

// Modulates dry-land linear matte albedo with Swisstopo warm-charcoal ink (#1a1612), shifting subtly lighter on
// ultra-dark volcanic basalt (< 0.04 albedo) before solar lighting, atmospheric scattering, and AgX tone mapping.
float3 applyNaturalSwisstopoContours(
    float3 linearMatteAlbedoRgb, float dryLandMask, float surfaceElevationMeters, float3 rawSurfaceGradient,
    float3 rightDirectionStep, float3 downDirectionStep, float planetRadiusMeters
) {
    if (uniforms.outputModeAndPadding.w == 0u) {
        return linearMatteAlbedoRgb;
    }
    const float landMask = smoothstep(0.35, 0.65, dryLandMask);
    if (landMask <= 0.0) {
        return linearMatteAlbedoRgb;
    }
    const float contourAlpha = landMask * evaluateAdaptiveTopographicContourAlpha(
        surfaceElevationMeters, rawSurfaceGradient, rightDirectionStep, downDirectionStep, planetRadiusMeters
    );
    if (contourAlpha <= 1.0e-4) {
        return linearMatteAlbedoRgb;
    }
    const float albedoLuminance = dot(linearMatteAlbedoRgb, float3(0.2126, 0.7152, 0.0722));
    const float darkBasaltBlend = 1.0 - smoothstep(0.015, 0.045, albedoLuminance);
    // Swisstopo warm charcoal #1a1612 in linear light, gently lifted toward warm stone over dark basalt.
    const float3 charcoalInkLinear = float3(0.0103, 0.0080, 0.0061);
    const float3 warmStoneInkLinear = float3(0.115, 0.100, 0.084);
    const float3 inkColorLinear = lerp(charcoalInkLinear, warmStoneInkLinear, darkBasaltBlend);
    return lerp(linearMatteAlbedoRgb, inkColorLinear, contourAlpha);
}

// Matches BuildDiagnosticSurfaceMapLayers.cpp datum-anchored dry topographic hypsometric palette identically.
float3 evaluateDatumAnchoredHypsometricSrgb(float bedrockElevationMeters) {
    const float negativeBoundMeters = min(uniforms.tileAtlasDatumAndElevationBounds.y, -1.0);
    const float positiveBoundMeters = max(uniforms.tileAtlasDatumAndElevationBounds.z, 1.0);
    const float normalizedPosition = bedrockElevationMeters < 0.0
        ? (0.5 * (1.0 - saturate(bedrockElevationMeters / negativeBoundMeters)))
        : (0.5 + 0.5 * saturate(bedrockElevationMeters / positiveBoundMeters));

    static const float stopPositions[8] = {0.00, 0.25, 0.48, 0.50, 0.58, 0.72, 0.88, 1.00};
    static const float3 stopColors[8] = {
        float3(0.09, 0.09, 0.11),
        float3(0.18, 0.16, 0.15),
        float3(0.30, 0.26, 0.21),
        float3(0.39, 0.37, 0.27),
        float3(0.50, 0.47, 0.32),
        float3(0.69, 0.55, 0.34),
        float3(0.84, 0.75, 0.62),
        float3(0.97, 0.96, 0.93),
    };
    [unroll]
    for (uint stopIndex = 0u; stopIndex < 7u; ++stopIndex) {
        if (normalizedPosition <= stopPositions[stopIndex + 1u] || stopIndex == 6u) {
            const float span = max(stopPositions[stopIndex + 1u] - stopPositions[stopIndex], 1.0e-5);
            const float fraction = saturate((normalizedPosition - stopPositions[stopIndex]) / span);
            return lerp(stopColors[stopIndex], stopColors[stopIndex + 1u], fraction);
        }
    }
    return stopColors[7];
}
