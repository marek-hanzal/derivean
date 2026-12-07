// The marker is anchored to the map fragment's physical direction, with geometry measured in pixels.
float orbitalPlayerArrowDistance(float2 offsetPixels, float2 headingPixels) {
    const float2 heading = normalize(headingPixels);
    const float across = abs(dot(offsetPixels, float2(-heading.y, heading.x)));
    const float along = dot(offsetPixels, heading);

    const float anchor = length(offsetPixels) - 3.2;
    const float shaft = max(across - 1.65, max(-along, along - 9.0));
    // Signed base edge keeps the filled head solid, including where it joins the shaft.
    const float headDistance = max(7.0 - along, across * 0.85 + along - 12.5);
    return min(anchor, min(shaft, headDistance));
}

float flatMapPlayerArrowDistance(float2 fragmentAngles, float4 playerFlatPose) {
    const float2 radiansPerPixel = float2(ddx(fragmentAngles.x), ddy(fragmentAngles.y));
    const float halfTurnRadians = 3.14159265358979323846;
    const float fullTurnRadians = 2.0 * halfTurnRadians;
    float2 offsetAngles = fragmentAngles - playerFlatPose.xy;
    offsetAngles.x -= fullTurnRadians * floor((offsetAngles.x + halfTurnRadians) / fullTurnRadians);
    if (any(abs(offsetAngles) > 16.0 * abs(radiansPerPixel))) {
        return 100.0;
    }
    return orbitalPlayerArrowDistance(offsetAngles / radiansPerPixel, playerFlatPose.zw / radiansPerPixel);
}

float globePlayerArrowDistance(
    float renderRadius,
    float3 globeDirection,
    float3 cameraPosition,
    float3 playerDirection,
    float3 playerHeading
) {
    const float3 directionPerPixelRight = ddx(globeDirection);
    const float3 directionPerPixelDown = ddy(globeDirection);
    const float markerExtent = 16.0 * (length(directionPerPixelRight) + length(directionPerPixelDown));
    const float3 directionOffset = globeDirection - playerDirection;
    if (dot(cameraPosition, playerDirection) <= renderRadius ||
        dot(directionOffset, directionOffset) > markerExtent * markerExtent ||
        dot(globeDirection, playerDirection) <= 0.0) {
        return 100.0;
    }
    const float3 right = cross(playerHeading, playerDirection);
    const float2 horizontal = float2(dot(directionPerPixelRight, right), dot(directionPerPixelRight, playerHeading));
    const float2 vertical = float2(dot(directionPerPixelDown, right), dot(directionPerPixelDown, playerHeading));
    const float determinant = horizontal.x * vertical.y - vertical.x * horizontal.y;
    if (abs(determinant) < 1.0e-12) {
        return 100.0;
    }

    const float2 tangentOffset = float2(dot(globeDirection, right), dot(globeDirection, playerHeading));
    // Invert the rendered tangent Jacobian. The front-facing gate rejects the other zero at the antipode.
    const float2 offsetPixels = float2(
        vertical.y * tangentOffset.x - vertical.x * tangentOffset.y,
        horizontal.x * tangentOffset.y - horizontal.y * tangentOffset.x
    ) / determinant;
    const float2 headingPixels = float2(-vertical.x, horizontal.x) / determinant;
    return orbitalPlayerArrowDistance(offsetPixels, headingPixels);
}

float3 shadeOrbitalPlayerArrow(float3 background, float distancePixels) {
    const float outline = 1.0 - smoothstep(0.7, 1.6, distancePixels);
    const float fill = 1.0 - smoothstep(-0.45, 0.45, distancePixels);
    return lerp(lerp(background, float3(0.005, 0.025, 0.038), outline), float3(0.15, 0.95, 1.0), fill);
}
