#pragma once

float circularSegmentArea(float radius, float chordOffset) {
    if (radius <= 1.0e-7) return 0.0;
    const float cosineHalfAngle = clamp(chordOffset / radius, -1.0, 1.0);
    return radius * radius * (acos(cosineHalfAngle) -
        sqrt(max(0.0, 1.0 - cosineHalfAngle * cosineHalfAngle)) * cosineHalfAngle);
}

float discHalfWidth(float radius, float height) {
    return sqrt(max(0.0, radius * radius - height * height));
}

float integrateDiscHalfWidth(float radius, float height) {
    if (radius <= 1.0e-7) return 0.0;
    const float unitHeight = clamp(height / radius, -1.0, 1.0);
    return 0.5 * radius * radius * (asin(unitHeight) + unitHeight * discHalfWidth(1.0, unitHeight));
}

float integrateDiscBoundary(float2 center, float radius, float side, float bottom, float top) {
    return center.x * (top - bottom) + side *
        (integrateDiscHalfWidth(radius, top - center.y) - integrateDiscHalfWidth(radius, bottom - center.y));
}

float integrateOverlapStrip(float2 center, float radius, float bottom, float top) {
    if (top <= bottom) return 0.0;
    const float middle = 0.5 * (bottom + top);
    const float solarWidth = discHalfWidth(1.0, middle);
    const float occulterWidth = discHalfWidth(radius, middle - center.y);
    const bool leftIsSolar = -solarWidth >= center.x - occulterWidth;
    const bool rightIsSolar = solarWidth <= center.x + occulterWidth;
    if (max(-solarWidth, center.x - occulterWidth) >= min(solarWidth, center.x + occulterWidth)) return 0.0;
    return integrateDiscBoundary(rightIsSolar ? float2(0.0) : center, rightIsSolar ? 1.0 : radius, 1.0, bottom, top) -
        integrateDiscBoundary(leftIsSolar ? float2(0.0) : center, leftIsSolar ? 1.0 : radius, -1.0, bottom, top);
}

// Each circle supplies the same boundary over a strip between rim intersections.
// Integrate those circular arcs exactly above the horizontal cut in the apparent-disk plane.
float evaluateClippedDiscOverlap(float2 center, float radius, float solarChord, float separation, float minimumSolarHeight) {
    if (radius <= 1.0e-7 || separation <= 1.0e-7) return 0.0;
    const float bottom = max(minimumSolarHeight, center.y - radius);
    const float top = min(1.0, center.y + radius);
    if (top <= bottom) return 0.0;
    const float intersectionMiddle = center.y * solarChord / separation;
    const float intersectionHalfHeight = abs(center.x) * discHalfWidth(1.0, solarChord) / separation;
    const float lowerRim = clamp(intersectionMiddle - intersectionHalfHeight, bottom, top);
    const float upperRim = clamp(intersectionMiddle + intersectionHalfHeight, bottom, top);
    return integrateOverlapStrip(center, radius, bottom, lowerRim) +
        integrateOverlapStrip(center, radius, lowerRim, upperRim) +
        integrateOverlapStrip(center, radius, upperRim, top);
}
