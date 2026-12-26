// Cartographic 0-degree UTC Prime Meridian line overlay for both the 3D orbital globe and 2:1 equirectangular flat map.
// Uses canonical geographic axes (+X = 0° Prime Meridian, -Z = +90°E, +Z = -90°W, +Y = North Pole) with exact
// screen-space derivative antialiasing and 1-pixel pole termination so the antimeridian (-X) is never drawn.
#pragma once

static const float3 primeMeridianAccentColor = float3(0.96, 0.82, 0.46);
static const float3 primeMeridianHaloColor = float3(0.04, 0.07, 0.11);
static const float primeMeridianCoreHalfWidthPixels = 0.65;
static const float primeMeridianHaloHalfWidthPixels = 1.65;
static const float primeMeridianCoreOpacity = 0.60;
static const float primeMeridianHaloOpacity = 0.44;

float3 compositePrimeMeridianStroke(float3 displayColor, float distancePixels, float visibilityMask) {
    if (visibilityMask <= 1.0e-4 || distancePixels > primeMeridianHaloHalfWidthPixels + 1.0) {
        return displayColor;
    }
    const float haloCoverage =
        (1.0 - smoothstep(primeMeridianHaloHalfWidthPixels - 0.5, primeMeridianHaloHalfWidthPixels + 0.5, distancePixels)) *
        primeMeridianHaloOpacity * visibilityMask;
    const float coreCoverage =
        (1.0 - smoothstep(primeMeridianCoreHalfWidthPixels - 0.45, primeMeridianCoreHalfWidthPixels + 0.45, distancePixels)) *
        primeMeridianCoreOpacity * visibilityMask;
    const float3 haloBlended = lerp(displayColor, primeMeridianHaloColor, haloCoverage);
    return lerp(haloBlended, primeMeridianAccentColor, coreCoverage);
}

float3 drawGlobePrimeMeridian(
    float3 displayColor, float3 surfaceNormal, float3 rightDirectionStep, float3 downDirectionStep, float surfaceCoverage
) {
    if (surfaceCoverage <= 1.0e-4 || surfaceNormal.x < -0.02) {
        return displayColor;
    }
    const float planeGradientLength = length(float2(rightDirectionStep.z, downDirectionStep.z));
    if (planeGradientLength <= 1.0e-7) {
        return displayColor;
    }
    const float distancePixels = abs(surfaceNormal.z) / planeGradientLength;
    if (distancePixels > primeMeridianHaloHalfWidthPixels + 1.0) {
        return displayColor;
    }
    const float hemisphereGradientLength = max(length(float2(rightDirectionStep.x, downDirectionStep.x)), 1.0e-6);
    const float primeHemisphereMask = smoothstep(-0.5, 0.5, surfaceNormal.x / hemisphereGradientLength);
    // Softly fade near the exact pole pinch so the meridian meets the pole cleanly without shimmering.
    const float poleCapMask = 1.0 - smoothstep(0.9992, 0.99985, abs(surfaceNormal.y));
    return compositePrimeMeridianStroke(displayColor, distancePixels, surfaceCoverage * primeHemisphereMask * poleCapMask);
}

float3 drawFlatMapPrimeMeridian(float3 displayColor, float longitudeRadians, float longitudePixelWidth) {
    static const float fullCircleRadians = 6.28318530718;
    const float wrappedDistanceRadians =
        abs(frac(longitudeRadians / fullCircleRadians + 0.5) - 0.5) * fullCircleRadians;
    const float distancePixels = wrappedDistanceRadians / max(longitudePixelWidth, 1.0e-7);
    return compositePrimeMeridianStroke(displayColor, distancePixels, 1.0);
}
