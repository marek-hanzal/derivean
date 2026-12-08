#pragma once

float orientedAreaTwice(float2 first, float2 second) {
    return first.x * second.y - first.y * second.x;
}

float unitDiscEdgeAreaTwice(float2 first, float2 second) {
    const float2 edge = second - first;
    const float edgeLengthSquared = dot(edge, edge);
    if (edgeLengthSquared == 0.0) return 0.0;
    const float closestFraction = -dot(first, edge) / edgeLengthSquared;
    const float2 closest = first + closestFraction * edge;
    const float remainingRadiusSquared = 1.0 - dot(closest, closest);
    if (remainingRadiusSquared > 0.0) {
        const float reach = sqrt(remainingRadiusSquared / edgeLengthSquared);
        const float enters = saturate(closestFraction - reach);
        const float leaves = saturate(closestFraction + reach);
        if (enters < leaves) {
            const float2 entry = first + enters * edge;
            const float2 exitPoint = first + leaves * edge;
            // Inside the circle use triangle area. Outside, replace the triangle with its circular sector.
            float area = orientedAreaTwice(entry, exitPoint);
            if (enters > 0.0) area += atan2(orientedAreaTwice(first, entry), dot(first, entry));
            if (leaves < 1.0) area += atan2(orientedAreaTwice(exitPoint, second), dot(exitPoint, second));
            return area;
        }
    }
    return atan2(orientedAreaTwice(first, second), dot(first, second));
}

float horizonSectorIntegral(float2 point) {
    // In coordinates translated by (1, 0), the circle's swept area is angle - y.
    // Evaluate the small difference without subtracting nearly equal floating-point numbers.
    const float tangent = point.y / (1.0 + point.x);
    const float tangentSquared = tangent * tangent;
    const float angleDifference = abs(tangent) < 0.1
        ? tangent * tangentSquared * (-1.0 / 3.0 + tangentSquared * (1.0 / 5.0 - tangentSquared / 7.0))
        : atan(tangent) - tangent;
    return angleDifference - tangent * point.x;
}

float horizonDiscEdgeAreaTwice(float2 first, float2 second) {
    const float2 edge = second - first;
    const float edgeLengthSquared = dot(edge, edge);
    if (edgeLengthSquared == 0.0) return 0.0;
    const float remainingRadiusSquared = -first.x * (2.0 + first.x) - first.y * first.y;
    const float projectedStart = dot(float2(1.0 + first.x, first.y), edge);
    const float discriminant = projectedStart * projectedStart + edgeLengthSquared * remainingRadiusSquared;
    if (discriminant > 0.0) {
        const float signedRoot = projectedStart >= 0.0 ? sqrt(discriminant) : -sqrt(discriminant);
        const float scaledRoot = -projectedStart - signedRoot;
        const float firstRoot = scaledRoot / edgeLengthSquared;
        const float secondRoot = -remainingRadiusSquared / scaledRoot;
        const float enters = saturate(min(firstRoot, secondRoot));
        const float leaves = saturate(max(firstRoot, secondRoot));
        if (enters < leaves) {
            const float2 entry = first + enters * edge;
            const float2 exitPoint = first + leaves * edge;
            return orientedAreaTwice(entry, exitPoint) +
                (horizonSectorIntegral(entry) - horizonSectorIntegral(first)) +
                (horizonSectorIntegral(second) - horizonSectorIntegral(exitPoint));
        }
    }
    return horizonSectorIntegral(second) - horizonSectorIntegral(first);
}

// Signed triangle and sector areas sum to the circle/polygon intersection (Gilbert et al. 2003,
// Appendix C). A nonzero clip direction also clips the footprint at a vertical half-plane.
float pixelAreaInsideUnitDisc(
    float2 center, float2 rightPerPixel, float2 downPerPixel, float clipCoordinate, float clipDirection,
    bool translatedToHorizon = false
) {
    const float2 halfRight = 0.5 * rightPerPixel;
    const float2 halfDown = 0.5 * downPerPixel;
    const float2 corners[4] = {
        center - halfRight - halfDown, center + halfRight - halfDown,
        center + halfRight + halfDown, center - halfRight + halfDown
    };
    float areaTwice = 0.0;
    float2 entry = float2(0.0);
    float2 exitPoint = float2(0.0);
    bool clipped = false;
    [unroll]
    for (uint edgeIndex = 0u; edgeIndex < 4u; ++edgeIndex) {
        float2 first = corners[edgeIndex];
        float2 second = corners[(edgeIndex + 1u) % 4u];
        const bool firstInside = clipDirection * (first.x - clipCoordinate) >= 0.0;
        const bool secondInside = clipDirection * (second.x - clipCoordinate) >= 0.0;
        if (!firstInside && !secondInside) continue;
        if (firstInside != secondInside) {
            const float fraction = (clipCoordinate - first.x) / (second.x - first.x);
            const float2 crossing = float2(clipCoordinate, lerp(first.y, second.y, fraction));
            if (firstInside) {
                second = crossing;
                exitPoint = crossing;
            } else {
                first = crossing;
                entry = crossing;
            }
            clipped = true;
        }
        areaTwice += translatedToHorizon
            ? horizonDiscEdgeAreaTwice(first, second) : unitDiscEdgeAreaTwice(first, second);
    }
    if (clipped) {
        areaTwice += translatedToHorizon
            ? horizonDiscEdgeAreaTwice(exitPoint, entry) : unitDiscEdgeAreaTwice(exitPoint, entry);
    }
    return 0.5 * abs(areaTwice);
}

float refractedSolarPixelCoverage(
    float3 viewRay, float3 viewRayRightPerPixel, float3 viewRayDownPerPixel,
    float3 outwardNormal, float3 sunDirection, float solarNormalCosine,
    float waterRefractiveIndex, float solarAngularRadiusRadians, out float maximumPixelSpanInDiscRadii
) {
    maximumPixelSpanInDiscRadii = 1.0;
    const float radiusSine = sin(solarAngularRadiusRadians);
    const float radiusCosine = cos(solarAngularRadiusRadians);
    if (solarNormalCosine <= -radiusSine) return 0.0;

    // Snell's law maps the tangential water direction to the air ray's orthographic projection.
    // Locally its pixel footprint is a parallelogram. The projected solar cap is an ellipse.
    const float3 solarTangent = sunDirection - solarNormalCosine * outwardNormal;
    const float3 airTangent = waterRefractiveIndex * (viewRay - dot(viewRay, outwardNormal) * outwardNormal);
    const float3 tangentRight = waterRefractiveIndex *
        (viewRayRightPerPixel - dot(viewRayRightPerPixel, outwardNormal) * outwardNormal);
    const float3 tangentDown = waterRefractiveIndex *
        (viewRayDownPerPixel - dot(viewRayDownPerPixel, outwardNormal) * outwardNormal);
    const float3 ellipseOffset = airTangent - solarTangent * radiusCosine;
    if (any(abs(ellipseOffset) > radiusSine + 0.5 * (abs(tangentRight) + abs(tangentDown)))) return 0.0;

    const float solarTangentLength = length(solarTangent);
    const float3 basisReference = abs(outwardNormal.x) < 0.9 ? float3(1.0, 0.0, 0.0) : float3(0.0, 0.0, 1.0);
    const float3 alongSun = solarTangentLength > 1.0e-5
        ? solarTangent / solarTangentLength
        : normalize(cross(basisReference, outwardNormal));
    const float3 acrossSun = cross(outwardNormal, alongSun);
    const float2 centerOffset = float2(dot(ellipseOffset, alongSun), dot(ellipseOffset, acrossSun));
    const float2 right = float2(dot(tangentRight, alongSun), dot(tangentRight, acrossSun));
    const float2 down = float2(dot(tangentDown, alongSun), dot(tangentDown, acrossSun));
    const float pixelArea = abs(orientedAreaTwice(right, down));
    if (pixelArea <= 0.0) return 0.0;

    const float absoluteSolarNormal = abs(solarNormalCosine);
    const float ellipseWidth = radiusSine * absoluteSolarNormal;
    if (solarNormalCosine >= radiusSine) {
        const float2 ellipseScale = float2(ellipseWidth, radiusSine);
        const float2 center = centerOffset / ellipseScale;
        const float2 rightInDisc = right / ellipseScale;
        const float2 downInDisc = down / ellipseScale;
        maximumPixelSpanInDiscRadii = max(length(rightInDisc), length(downInDisc));
        const float2 extent = 0.5 * (abs(rightInDisc) + abs(downInDisc));
        if (length(max(abs(center) - extent, 0.0)) >= 1.0) return 0.0;
        if (length(abs(center) + extent) <= 1.0) return 1.0;
        return saturate(pixelAreaInsideUnitDisc(center, rightInDisc, downInDisc, 0.0, 0.0)
            * ellipseWidth * radiusSine / pixelArea);
    }

    // When the solar cap crosses the local horizon, split at the line where its tangential
    // dot product already reaches cos(radius). The front hemisphere projects to the unit disc.
    // Above that line the front disc is fully illuminated for a Sun above the horizon. For a
    // Sun below it, subtract the ellipse there. The latter is the blocked part of the crescent.
    // Keep x coordinates relative to the critical rim. The factored differences preserve the
    // small range of a horizon crescent without cancellation in either its location or area.
    const float normalSquared = solarNormalCosine * solarNormalCosine;
    const float radiusSquared = radiusSine * radiusSine;
    const float solarTangentSine = sqrt(1.0 - normalSquared);
    const float ellipseCenterFromRim = -(normalSquared + radiusSquared - normalSquared * radiusSquared) /
        (1.0 + solarTangentSine * radiusCosine);
    const float horizonSplitFromRim = (normalSquared - radiusSquared) /
        (solarTangentSine * (radiusCosine + solarTangentSine));
    const float2 airCenterFromRim = float2(centerOffset.x + ellipseCenterFromRim, centerOffset.y);
    float area = pixelAreaInsideUnitDisc(airCenterFromRim, right, down, horizonSplitFromRim, 1.0, true);
    // At vanishing width the ellipse is thinner than a float spacing at the projected horizon.
    if (ellipseWidth > 5.0e-8) {
        const float2 ellipseScale = float2(ellipseWidth, radiusSine);
        const float side = solarNormalCosine >= 0.0 ? 1.0 : -1.0;
        const float ellipseArea = pixelAreaInsideUnitDisc(centerOffset / ellipseScale, right / ellipseScale,
            down / ellipseScale, radiusCosine * absoluteSolarNormal / (solarTangentSine * radiusSine), -side)
            * ellipseWidth * radiusSine;
        area += side * ellipseArea;
    }
    return saturate(area / pixelArea);
}
