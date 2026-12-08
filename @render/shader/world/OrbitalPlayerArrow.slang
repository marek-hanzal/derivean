// Shape dimensions are in logical window pixels. Convert to drawable pixels for coverage and filtering.
static const float orbitalPlayerArrowExtentPixels = 21.0;
static const float2 orbitalPlayerArrowTip = float2(0.0, 17.0);
static const float2 orbitalPlayerArrowShoulder = float2(12.0, -12.0);
static const float orbitalPlayerArrowOutlinePixels = 1.35;
static const float orbitalPlayerArrowFilterRadiusPixels = 0.5;

float orbitalPlayerArrowEdgeDistanceSquared(float2 point, float2 start, float2 end) {
    const float2 edge = end - start;
    const float2 offset = point - start;
    const float alongEdge = saturate(dot(offset, edge) / dot(edge, edge));
    const float2 separation = offset - alongEdge * edge;
    return dot(separation, separation);
}

float orbitalPlayerArrowDistance(float2 offsetPixels, float2 heading, float displayPixelScale) {
    const float2 point = float2(
        abs(dot(offsetPixels, float2(-heading.y, heading.x))),
        dot(offsetPixels, heading)
    ) / displayPixelScale;
    const float2 tip = orbitalPlayerArrowTip;
    const float2 shoulder = orbitalPlayerArrowShoulder;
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
    const float2 radiansPerPixel = abs(float2(ddx(fragmentAngles.x), ddy(fragmentAngles.y)));
    const float halfTurnRadians = 3.14159265358979323846;
    const float fullTurnRadians = 2.0 * halfTurnRadians;
    const float poleLatitude = halfTurnRadians * 0.5;
    float2 offsetAngles = fragmentAngles - playerFlatPose.xy;
    offsetAngles.x -= fullTurnRadians * floor((offsetAngles.x + halfTurnRadians) / fullTurnRadians);

    // The center can move by at most one glyph radius in latitude.
    const float extentPixels = orbitalPlayerArrowExtentPixels * displayPixelScale + orbitalPlayerArrowFilterRadiusPixels;
    if (any(abs(offsetAngles) > float2(1.0, 2.0) * extentPixels * radiansPerPixel)) {
        return 100.0;
    }

    const float2 heading = normalize(playerFlatPose.zw / radiansPerPixel);
    const float tipNorth = orbitalPlayerArrowTip.y * heading.y;
    const float shoulderNorth = orbitalPlayerArrowShoulder.y * heading.y;
    const float shoulderNorthRadius = orbitalPlayerArrowShoulder.x * abs(heading.x);
    const float paddingPixels = orbitalPlayerArrowOutlinePixels * displayPixelScale + orbitalPlayerArrowFilterRadiusPixels;
    const float southExtentPixels =
        -min(tipNorth, shoulderNorth - shoulderNorthRadius) * displayPixelScale + paddingPixels;
    const float northExtentPixels =
        max(tipNorth, shoulderNorth + shoulderNorthRadius) * displayPixelScale + paddingPixels;
    const float markerLatitude = clamp(
        playerFlatPose.y,
        -poleLatitude + southExtentPixels * radiansPerPixel.y,
        poleLatitude - northExtentPixels * radiansPerPixel.y
    );
    offsetAngles.y = fragmentAngles.y - markerLatitude;
    return orbitalPlayerArrowDistance(offsetAngles / radiansPerPixel, heading, displayPixelScale);
}

static const float3 orbitalPlayerArrowOutlineColor = float3(0.005, 0.025, 0.038);
static const float3 orbitalPlayerArrowFillColor = float3(0.15, 0.95, 1.0);

float2 orbitalPlayerArrowCoverage(float distancePixels, float displayPixelScale) {
    const float outlineWidthPixels = orbitalPlayerArrowOutlinePixels * displayPixelScale;
    const float filterRadiusPixels = orbitalPlayerArrowFilterRadiusPixels;
    const float outline = 1.0 - smoothstep(
        outlineWidthPixels - filterRadiusPixels, outlineWidthPixels + filterRadiusPixels, distancePixels
    );
    const float fill = 1.0 - smoothstep(-filterRadiusPixels, filterRadiusPixels, distancePixels);
    return float2(outline, fill);
}

float3 shadeOrbitalPlayerArrow(float3 background, float distancePixels, float displayPixelScale) {
    const float2 coverage = orbitalPlayerArrowCoverage(distancePixels, displayPixelScale);
    return lerp(lerp(background, orbitalPlayerArrowOutlineColor, coverage.x), orbitalPlayerArrowFillColor, coverage.y);
}
