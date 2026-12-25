#pragma once

float globeLabelSegmentDistance(float2 point, float2 start, float2 end) {
    const float2 edge = end - start;
    const float fraction = saturate(dot(point - start, edge) / dot(edge, edge));
    return length(point - (start + fraction * edge));
}

float poleLetterDistance(float2 point, bool north) {
    if (north) {
        const float left = globeLabelSegmentDistance(point, float2(-4.5, -6.5), float2(-4.5, 6.5));
        const float diagonal = globeLabelSegmentDistance(point, float2(-4.5, 6.5), float2(4.5, -6.5));
        const float right = globeLabelSegmentDistance(point, float2(4.5, -6.5), float2(4.5, 6.5));
        return min(diagonal, min(left, right));
    }

    // The lower half of the letter is the upper half rotated by a half turn.
    const float2 folded = point.y >= 0.0 ? point : -point;
    const float top = globeLabelSegmentDistance(folded, float2(4.0, 6.5), float2(-2.5, 6.5));
    const float upperLeft = globeLabelSegmentDistance(folded, float2(-2.5, 6.5), float2(-5.0, 4.0));
    const float middleLeft = globeLabelSegmentDistance(folded, float2(-5.0, 4.0), float2(-2.5, 0.0));
    const float middle = globeLabelSegmentDistance(folded, float2(-2.5, 0.0), float2(2.5, 0.0));
    return min(min(top, upperLeft), min(middleLeft, middle));
}

static const float3 globeAxisInk = float3(0.04, 0.07, 0.11);

float3 drawGlobePoleDot(float3 displayColor, float2 offsetPixels, float3 accent, bool facingCamera) {
    const float dotRadius = length(offsetPixels);
    if (dotRadius > 6.5) return displayColor;
    const float dotOutline = saturate(6.5 - dotRadius);
    const float dotFill = facingCamera ? saturate(4.8 - dotRadius) : saturate(1.3 - abs(dotRadius - 3.8));
    return lerp(lerp(displayColor, globeAxisInk, dotOutline), accent, dotFill);
}

float3 drawGlobePoleLabel(float3 displayColor, float2 offsetPixels, float3 accent, bool north) {
    const float badgeDistance = length(offsetPixels);
    if (badgeDistance > 12.5) return displayColor;
    const float badgeEdge = saturate(12.5 - badgeDistance);
    const float badgeFill = saturate(11.25 - badgeDistance);
    const float letter = saturate(1.65 - poleLetterDistance(offsetPixels, north));
    return lerp(lerp(lerp(displayColor, accent, badgeEdge), globeAxisInk, badgeFill), accent, letter);
}

float3 drawGlobeAxis(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 projectedNorthAxis,
    float4 projectedSouthAxis, float planetCoverage, float cameraHeight, float globeRadius, float altitudeUnits) {
    // Fade spin-axis guide cleanly away during regional/deep zoom so it never bisects close-up terrain.
    const float axisVisibility = smoothstep(0.55 * globeRadius, 1.75 * globeRadius, altitudeUnits);
    if (axisVisibility <= 1.0e-4) return displayColor;

    const float2 screenPixels = clipCoordinates / pixelSize;
    const float2 northPolePixels = projectedNorthAxis.xy / pixelSize;
    const float2 northGuidePixels = projectedNorthAxis.zw / pixelSize;
    const float2 southPolePixels = projectedSouthAxis.xy / pixelSize;
    const float2 southGuidePixels = projectedSouthAxis.zw / pixelSize;
    const float2 axisVector = northGuidePixels - southGuidePixels;
    const float axisLength = length(axisVector);
    const float2 axisDirection = axisLength > 0.5 ? (axisVector / axisLength) : float2(0.0, 1.0);
    const float labelOffsetPixels = 24.0;
    const float2 northLabelPixels = northGuidePixels + axisDirection * labelOffsetPixels;
    const float2 southLabelPixels = southGuidePixels - axisDirection * labelOffsetPixels;

    const float2 minimumBound =
        min(min(northLabelPixels, southLabelPixels), min(northPolePixels, southPolePixels)) - float2(14.0);
    const float2 maximumBound =
        max(max(northLabelPixels, southLabelPixels), max(northPolePixels, southPolePixels)) + float2(14.0);
    if (any(screenPixels < minimumBound) || any(screenPixels > maximumBound)) return displayColor;

    const float3 northAccent = float3(0.47, 0.84, 0.95);
    const float3 southAccent = float3(1.0, 0.78, 0.49);
    float3 color = displayColor;
    if (axisLength > 0.5) {
        const float axisDistance = globeLabelSegmentDistance(screenPixels, southGuidePixels, northGuidePixels);
        const float stroke = saturate(1.4 - axisDistance);
        const float alongAxisPixels = dot(screenPixels - southGuidePixels, axisDirection);
        const float dashPhasePixels = abs(frac(alongAxisPixels / 18.0 + 0.5) - 0.5) * 18.0;
        const float dash = smoothstep(4.0, 5.0, dashPhasePixels);
        const float opacity = lerp(0.85, 0.60 * dash, planetCoverage);
        color = lerp(color, float3(0.57, 0.77, 0.93), stroke * opacity);
    }
    color = drawGlobePoleDot(color, screenPixels - northPolePixels, northAccent, cameraHeight >= globeRadius);
    color = drawGlobePoleDot(color, screenPixels - southPolePixels, southAccent, cameraHeight <= -globeRadius);
    if (axisLength > 8.0 || cameraHeight >= 0.0) {
        color = drawGlobePoleLabel(color, screenPixels - northLabelPixels, northAccent, true);
    }
    if (axisLength > 8.0 || cameraHeight < 0.0) {
        color = drawGlobePoleLabel(color, screenPixels - southLabelPixels, southAccent, false);
    }
    return lerp(displayColor, color, axisVisibility);
}
