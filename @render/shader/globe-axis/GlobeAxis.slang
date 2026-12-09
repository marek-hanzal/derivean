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

float3 drawGlobePole(float3 displayColor, float2 offsetPixels, bool north, bool facingCamera) {
    if (abs(offsetPixels.y) > 13.0) return displayColor;
    const float3 accent = north ? float3(0.47, 0.84, 0.95) : float3(1.0, 0.78, 0.49);
    const float3 ink = float3(0.04, 0.07, 0.11);
    const float dotRadius = length(offsetPixels);
    const float dotOutline = saturate(6.5 - dotRadius);
    const float dotFill = facingCamera ? saturate(4.8 - dotRadius) : saturate(1.3 - abs(dotRadius - 3.8));
    const float3 poleColor = lerp(lerp(displayColor, ink, dotOutline), accent, dotFill);

    const float2 letterOffset = offsetPixels - float2(23.0, 0.0);
    const float badgeDistance = length(letterOffset);
    if (badgeDistance > 13.0) return poleColor;
    const float badgeEdge = saturate(12.5 - badgeDistance);
    const float badgeFill = saturate(11.25 - badgeDistance);
    const float letter = saturate(1.65 - poleLetterDistance(letterOffset, north));
    return lerp(lerp(lerp(poleColor, accent, badgeEdge), ink, badgeFill), accent, letter);
}

float3 drawGlobeAxis(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 projectedAxis,
    float planetCoverage, float cameraHeight, float globeRadius) {
    const float2 screenPixels = clipCoordinates / pixelSize;
    if (screenPixels.x < -7.0 || screenPixels.x > 36.0) return displayColor;
    const float4 axisPixels = projectedAxis / pixelSize.y;
    if (screenPixels.y < min(axisPixels.y - 13.0, axisPixels.w) ||
        screenPixels.y > max(axisPixels.x + 13.0, axisPixels.z)) return displayColor;

    const float spanCoverage = saturate(min(axisPixels.z - screenPixels.y, screenPixels.y - axisPixels.w));
    const float stroke = saturate(1.4 - abs(screenPixels.x)) * spanCoverage;
    const float dashPhasePixels = abs(frac(screenPixels.y / 18.0 + 0.5) - 0.5) * 18.0;
    const float dash = smoothstep(4.0, 5.0, dashPhasePixels);
    const float opacity = lerp(0.85, 0.60 * dash, planetCoverage);
    float3 color = lerp(displayColor, float3(0.57, 0.77, 0.93), stroke * opacity);
    color = drawGlobePole(color, float2(screenPixels.x, screenPixels.y - axisPixels.x), true, cameraHeight >= globeRadius);
    return drawGlobePole(color, float2(screenPixels.x, screenPixels.y - axisPixels.y), false, cameraHeight <= -globeRadius);
}
