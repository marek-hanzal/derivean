// Shape dimensions are in logical window pixels. Convert to drawable pixels for coverage and filtering.
static const float orbitalPlayerArrowExtentPixels = 21.0;
static const float orbitalPlayerArrowRearPixels = 12.0;
static const float orbitalPlayerArrowOutlinePixels = 1.35;

float orbitalPlayerArrowEdgeDistanceSquared(float2 point, float2 start, float2 end) {
    const float2 edge = end - start;
    const float2 offset = point - start;
    const float alongEdge = saturate(dot(offset, edge) / dot(edge, edge));
    const float2 separation = offset - alongEdge * edge;
    return dot(separation, separation);
}

float orbitalPlayerArrowDistance(float2 offsetPixels, float2 headingPixels, float displayPixelScale) {
    const float2 heading = normalize(headingPixels);
    const float2 point = float2(
        abs(dot(offsetPixels, float2(-heading.y, heading.x))),
        dot(offsetPixels, heading)
    ) / displayPixelScale;
    const float2 tip = float2(0.0, 17.0);
    const float2 shoulder = float2(12.0, -orbitalPlayerArrowRearPixels);
    const float2 notch = float2(0.0, -4.5);

    // Mirror one half across the heading axis. Only the two silhouette edges contribute
    // to the distance so the fill and outline stay continuous through the middle.
    const float2 frontEdge = shoulder - tip;
    const float2 rearEdge = notch - shoulder;
    const bool inside =
        dot(point - tip, float2(-frontEdge.y, frontEdge.x)) <= 0.0 &&
        dot(point - shoulder, float2(-rearEdge.y, rearEdge.x)) <= 0.0;
    const float distanceSquared = min(
        orbitalPlayerArrowEdgeDistanceSquared(point, tip, shoulder),
        orbitalPlayerArrowEdgeDistanceSquared(point, shoulder, notch)
    );
    return (inside ? -1.0 : 1.0) * sqrt(distanceSquared) * displayPixelScale;
}

float flatMapPlayerArrowDistance(float2 fragmentAngles, float4 playerFlatPose, float displayPixelScale) {
    const float2 radiansPerPixel = float2(ddx(fragmentAngles.x), ddy(fragmentAngles.y));
    const float halfTurnRadians = 3.14159265358979323846;
    const float fullTurnRadians = 2.0 * halfTurnRadians;
    float2 offsetAngles = fragmentAngles - playerFlatPose.xy;
    offsetAngles.x -= fullTurnRadians * floor((offsetAngles.x + halfTurnRadians) / fullTurnRadians);
    if (abs(playerFlatPose.y) == halfTurnRadians * 0.5) {
        // The polar heading points into the map. Leave room for the rear corners and their outline.
        const float insetPixels = (orbitalPlayerArrowRearPixels + orbitalPlayerArrowOutlinePixels) * displayPixelScale + 1.0;
        offsetAngles.y -= playerFlatPose.w * insetPixels * abs(radiansPerPixel.y);
    }
    if (any(abs(offsetAngles) > orbitalPlayerArrowExtentPixels * displayPixelScale * abs(radiansPerPixel))) {
        return 100.0;
    }
    return orbitalPlayerArrowDistance(offsetAngles / radiansPerPixel, playerFlatPose.zw / radiansPerPixel, displayPixelScale);
}

float globePlayerArrowDistance(
    float renderRadius,
    float3 globeDirection,
    float3 cameraPosition,
    float3 playerDirection,
    float3 playerHeading,
    float displayPixelScale
) {
    const float3 directionPerPixelRight = ddx(globeDirection);
    const float3 directionPerPixelDown = ddy(globeDirection);
    const float markerExtent = orbitalPlayerArrowExtentPixels * displayPixelScale *
        (length(directionPerPixelRight) + length(directionPerPixelDown));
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
    return orbitalPlayerArrowDistance(offsetPixels, headingPixels, displayPixelScale);
}

float3 shadeOrbitalPlayerArrow(float3 background, float distancePixels, float displayPixelScale) {
    const float outlineWidthPixels = orbitalPlayerArrowOutlinePixels * displayPixelScale;
    const float outline = 1.0 - smoothstep(outlineWidthPixels - 0.5, outlineWidthPixels + 0.5, distancePixels);
    const float fill = 1.0 - smoothstep(-0.5, 0.5, distancePixels);
    return lerp(lerp(background, float3(0.005, 0.025, 0.038), outline), float3(0.15, 0.95, 1.0), fill);
}
