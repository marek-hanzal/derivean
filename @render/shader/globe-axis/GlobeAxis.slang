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

float3 drawGlobeAxis(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 projectedAxis,
    float planetCoverage, float cameraHeight, float globeRadius) {
    const float2 screenPixels = clipCoordinates / pixelSize;
    if (abs(screenPixels.x) > 12.5) return displayColor;
    const float4 axisPixels = projectedAxis / pixelSize.y;
    const float labelOffsetPixels = 24.0;
    const float northLabelY = axisPixels.z + labelOffsetPixels;
    const float southLabelY = axisPixels.w - labelOffsetPixels;
    if (screenPixels.y < southLabelY - 12.5 || screenPixels.y > northLabelY + 12.5) return displayColor;

    const float spanCoverage = saturate(min(axisPixels.z - screenPixels.y, screenPixels.y - axisPixels.w));
    const float stroke = saturate(1.4 - abs(screenPixels.x)) * spanCoverage;
    const float dashPhasePixels = abs(frac(screenPixels.y / 18.0 + 0.5) - 0.5) * 18.0;
    const float dash = smoothstep(4.0, 5.0, dashPhasePixels);
    const float opacity = lerp(0.85, 0.60 * dash, planetCoverage);
    const float3 northAccent = float3(0.47, 0.84, 0.95);
    const float3 southAccent = float3(1.0, 0.78, 0.49);
    float3 color = lerp(displayColor, float3(0.57, 0.77, 0.93), stroke * opacity);
    color = drawGlobePoleDot(color, float2(screenPixels.x, screenPixels.y - axisPixels.x), northAccent, cameraHeight >= globeRadius);
    color = drawGlobePoleDot(color, float2(screenPixels.x, screenPixels.y - axisPixels.y), southAccent, cameraHeight <= -globeRadius);
    color = drawGlobePoleLabel(color, float2(screenPixels.x, screenPixels.y - northLabelY), northAccent, true);
    return drawGlobePoleLabel(color, float2(screenPixels.x, screenPixels.y - southLabelY), southAccent, false);
}
