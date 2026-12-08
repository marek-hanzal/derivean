#pragma once

struct OrbitalGlobeBoundsNode {
    float3 minimumDirection;
    uint subtreeEnd;
    float3 maximumDirection;
    uint firstTriangleVertex;
};

// Ray–box slab intersection following Pharr, Jakob & Humphreys (2023), credited in docs/credits.md.
bool sightLineOverlapsGlobeBounds(
    OrbitalGlobeBoundsNode bounds, float3 origin, float3 direction, float maximumDistance, float baseRadius
) {
    const float minimumRadius = baseRadius + minimumOrbitalGlobeRelief;
    const float maximumRadius = baseRadius + maximumOrbitalGlobeRelief;
    const float3 minimum = min(bounds.minimumDirection * minimumRadius, bounds.minimumDirection * maximumRadius);
    const float3 maximum = max(bounds.maximumDirection * minimumRadius, bounds.maximumDirection * maximumRadius);
    float entryDistance = 0.0;
    float exitDistance = maximumDistance;
    for (uint axis = 0u; axis < 3u; ++axis) {
        if (abs(direction[axis]) <= 1.0e-8) {
            if (origin[axis] < minimum[axis] || origin[axis] > maximum[axis]) {
                return false;
            }
        } else {
            const float entry = (minimum[axis] - origin[axis]) / direction[axis];
            const float exit = (maximum[axis] - origin[axis]) / direction[axis];
            entryDistance = max(entryDistance, min(entry, exit));
            exitDistance = min(exitDistance, max(entry, exit));
        }
    }
    return entryDistance <= exitDistance;
}

bool globeTriangleCrossesSightLine(
    float3 first, float3 second, float3 third, float3 origin, float3 direction, float maximumDistance
) {
    const float3 firstEdge = second - first;
    const float3 secondEdge = third - first;
    const float3 normal = cross(firstEdge, secondEdge);
    const float facing = dot(normal, direction);
    if (facing <= 0.0) {
        return false;
    }
    // A small globe-space offset absorbs roundoff when the sight line starts on this triangle
    // or an adjacent triangle at the same vertex. The ray only tests front-facing render triangles.
    const float distance = dot(normal, first - origin) / facing;
    if (distance <= 5.0e-5 || distance >= maximumDistance) {
        return false;
    }
    const float3 hit = origin + direction * distance;
    const float normalSquared = dot(normal, normal);
    const float secondWeight = dot(cross(hit - first, secondEdge), normal) / normalSquared;
    const float thirdWeight = dot(cross(firstEdge, hit - first), normal) / normalSquared;
    // Include shared edges even if the single-precision intersection is just outside one triangle.
    const float edgeRoundoff = 2.0e-5;
    return secondWeight >= -edgeRoundoff && thirdWeight >= -edgeRoundoff &&
        secondWeight + thirdWeight <= 1.0 + edgeRoundoff;
}
