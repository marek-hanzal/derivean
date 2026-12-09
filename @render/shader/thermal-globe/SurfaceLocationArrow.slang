#pragma once

// The arrow tip marks the player location. Its size is fixed in drawable pixels.
float3 drawSurfaceLocationArrow(float3 displayColor, float2 clipCoordinates, float2 pixelSize, float4 arrow) {
    const float2 offset = (clipCoordinates - arrow.xy) / pixelSize;
    const float height = offset.y;
    const float tipHalfWidth = clamp(height * 0.8, 0.0, 9.0);
    const float interior = max(min(min(height, 11.0 - height), tipHalfWidth - abs(offset.x)),
        min(min(height - 10.0, 23.0 - height), 3.0 - abs(offset.x)));
    const float outline = smoothstep(-1.75, -0.75, interior) * arrow.z;
    const float fill = smoothstep(-0.5, 0.5, interior) * arrow.z;
    return lerp(lerp(displayColor, float3(0.025, 0.042, 0.06), outline), float3(0.32, 0.93, 1.0), fill);
}
