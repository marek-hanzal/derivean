#pragma once

static const float2 arrowRearCorner = float2(36.0, 92.0);
static const float2 arrowRearNotch = float2(0.0, 64.0);
// Both halves are triangles sharing the tip and notch. Their common centroid height is their mean vertex height.
static const float arrowCenterY = (arrowRearCorner.y + arrowRearNotch.y) / 3.0;

float distanceToArrowEdge(float2 point, float2 start, float2 end) {
    const float2 edge = end - start;
    const float alongEdge = saturate(dot(point - start, edge) / dot(edge, edge));
    return length(point - (start + alongEdge * edge));
}

// Local positive Y runs back toward the tail. The front-on size is in drawable pixels.
float3 shadeSurfaceLocationArrow(float3 displayColor, float2 centeredOffset, float edgeWidth, float opacity) {
    const float2 offset = centeredOffset + float2(0.0, arrowCenterY);
    const float2 tip = float2(0.0, 0.0);
    const float outlinePixels = 4.0;
    const float2 point = float2(abs(offset.x), offset.y);
    if (any(point > arrowRearCorner + 0.5 * edgeWidth) || point.y < -0.5 * edgeWidth) return displayColor;

    const float halfWidth = point.y * (arrowRearCorner.x / arrowRearCorner.y);
    const float rearEdge = lerp(arrowRearNotch.y, arrowRearCorner.y, point.x / arrowRearCorner.x);
    const bool inside = point.x <= halfWidth && point.y <= rearEdge;
    const float edgeDistance = min(distanceToArrowEdge(point, tip, arrowRearCorner),
        distanceToArrowEdge(point, arrowRearCorner, arrowRearNotch));
    const float signedDistancePixels = inside ? edgeDistance : -edgeDistance;
    const float coverage = opacity * saturate(signedDistancePixels / edgeWidth + 0.5);
    const float fill = opacity * saturate((signedDistancePixels - outlinePixels) / edgeWidth + 0.5);
    const float3 blackOutline = float3(0.01, 0.01, 0.015);
    const float3 blackFace = float3(0.075, 0.075, 0.085);
    const float3 redFace = float3(0.89, 0.085, 0.14);
    const float3 face = lerp(blackFace, redFace, saturate(offset.x / edgeWidth + 0.5));
    return lerp(displayColor, blackOutline, coverage) + (face - blackOutline) * fill;
}

// The plate layer already has velocity arrows. Leave the selected
// contact visible through a small open sight with a red heading tick.
float3 shadePlateLocation(float3 color, float2 offset, float edgeWidth, float opacity) {
    const float ring = abs(length(offset) - 12.0);
    const float tick = distanceToArrowEdge(offset, float2(0.0, -13.0), float2(0.0, -24.0));
    const float distance = min(ring, tick);
    const float outline = opacity * saturate((3.0 - distance) / edgeWidth + 0.5);
    const float ink = opacity * saturate((1.5 - distance) / edgeWidth + 0.5);
    const float3 face = tick < ring ? float3(1.0, 0.21, 0.35) : float3(1.0);
    return lerp(lerp(color, float3(0.025), outline), face, ink);
}

float3 drawFlatSurfaceLocationArrow(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 marker,
    bool plateLayer) {
    const float2 heading = marker.zw;
    if (dot(heading, heading) == 0.0) return displayColor;
    const float2 right = float2(heading.y, -heading.x);
    const float2 offset = (clipCoordinates - marker.xy) / pixelSize;
    const float2 local = float2(dot(offset, right), -dot(offset, heading));
    if (plateLayer) return shadePlateLocation(displayColor, local, 1.0, 1.0);
    return shadeSurfaceLocationArrow(displayColor, local, 1.0, 1.0);
}

float2 projectedGlobeMarkerOffset(float3 normal, float3 markerNormal, float3 heading, float3 right,
    float referenceEyeRadius, float projectionPixels) {
    const float depth = referenceEyeRadius - dot(normal, markerNormal);
    return float2(dot(normal, right), -dot(normal, heading)) / (depth * projectionPixels);
}

float3 drawGlobeSurfaceLocationArrow(float3 displayColor, float3 normal, float3 rightDirectionStep, float3 downDirectionStep,
    float verticalPixelSize, float planetCoverage, float4 markerNormalAndDepth, float4 markerHeadingAndProjectionScale,
    bool plateLayer) {
    if (markerNormalAndDepth.w <= 0.0 || planetCoverage <= 0.0) return displayColor;
    // Sample the painted patch by projecting the visible globe point into a head-on view of the marker.
    // Its reference depth matches the real view at the player, keeping the head-on size stable with zoom.
    const float referenceEyeRadius = 1.0 + markerNormalAndDepth.w;
    const float3 markerNormal = markerNormalAndDepth.xyz;
    if (dot(normal, markerNormal) * referenceEyeRadius <= 1.0) return displayColor;
    const float3 heading = markerHeadingAndProjectionScale.xyz;
    const float3 right = cross(heading, markerNormal);
    const float projectionPixels = markerHeadingAndProjectionScale.w * verticalPixelSize;
    const float2 offset = projectedGlobeMarkerOffset(normal, markerNormal, heading, right, referenceEyeRadius, projectionPixels);
    const float maximumEdgeWidth = 6.0;
    const float offsetFromTipY = offset.y + arrowCenterY;
    if (any(float2(abs(offset.x), offsetFromTipY) > arrowRearCorner + 0.5 * maximumEdgeWidth) ||
        offsetFromTipY < -0.5 * maximumEdgeWidth) return displayColor;
    const float2 adjacentRight = projectedGlobeMarkerOffset(normal + rightDirectionStep, markerNormal, heading, right,
        referenceEyeRadius, projectionPixels);
    const float2 adjacentDown = projectedGlobeMarkerOffset(normal + downDirectionStep, markerNormal, heading, right,
        referenceEyeRadius, projectionPixels);
    const float edgeWidth = clamp(max(length(adjacentRight - offset), length(adjacentDown - offset)), 0.75, maximumEdgeWidth);
    if (plateLayer) return shadePlateLocation(displayColor, offset, edgeWidth, planetCoverage);
    return shadeSurfaceLocationArrow(displayColor, offset, edgeWidth, planetCoverage);
}
