#pragma once

float distanceToArrowEdge(float2 point, float2 start, float2 end) {
    const float2 edge = end - start;
    const float alongEdge = saturate(dot(point - start, edge) / dot(edge, edge));
    return length(point - (start + alongEdge * edge));
}

// The projection places the tip. The silhouette and outline are defined in drawable pixels.
float3 drawSurfaceLocationArrow(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 arrow) {
    if (arrow.z <= 0.0) return displayColor;
    const float2 tip = float2(0.0, 0.0);
    const float2 rearCorner = float2(36.0, 92.0);
    const float2 rearNotch = float2(0.0, 64.0);
    const float outlinePixels = 4.0;
    const float2 pixelOffset = (clipCoordinates - arrow.xy) / pixelSize;
    const float2 point = float2(abs(pixelOffset.x), pixelOffset.y);
    if (any(point > rearCorner + 0.5) || point.y < -0.5) return displayColor;

    const float halfWidth = point.y * (rearCorner.x / rearCorner.y);
    const float rearEdge = lerp(rearNotch.y, rearCorner.y, point.x / rearCorner.x);
    const bool inside = point.x <= halfWidth && point.y <= rearEdge;
    const float edgeDistance = min(distanceToArrowEdge(point, tip, rearCorner), distanceToArrowEdge(point, rearCorner, rearNotch));
    const float signedDistancePixels = inside ? edgeDistance : -edgeDistance;
    const float coverage = saturate(signedDistancePixels + 0.5);
    const float fill = saturate(signedDistancePixels - outlinePixels + 0.5);
    const float3 blackOutline = float3(0.01, 0.01, 0.015);
    const float3 blackFace = float3(0.075, 0.075, 0.085);
    const float3 redFace = float3(0.89, 0.085, 0.14);
    const float3 face = lerp(blackFace, redFace, saturate(pixelOffset.x + 0.5));
    return lerp(displayColor, blackOutline, coverage) + (face - blackOutline) * fill;
}
