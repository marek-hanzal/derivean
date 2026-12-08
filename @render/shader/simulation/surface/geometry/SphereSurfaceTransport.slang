#pragma once

#include "simulation/surface/geometry/SphereSurfaceProjection.slang"

struct SphereSurfaceTangentFrame {
    float3 radial;
    float3 firstTangent;
    float3 secondTangent;
};

SphereSurfaceTangentFrame sphereSurfaceTangentFrame(
    SphereSurfaceFaceFrame face, SphereSurfaceProjection point
) {
    const float3 radial = normalize(sphereSurfaceFaceToEarthFixed(face, point.direction.high));
    const float3 secondTangent = normalize(cross(radial, face.axisU));
    return {radial, normalize(cross(secondTangent, radial)), secondTangent};
}

// Use the ordered endpoints from the canonical edge owner, on a single tile of that face.
SphereSurfaceTangentFrame sphereSurfaceEdgeFrame(
    SphereSurfaceFaceFrame face, SphereSurfaceProjection first, SphereSurfaceProjection second,
    DoubleSingleGeometryVector faceChord
) {
    const float3 radial = normalize(sphereSurfaceFaceToEarthFixed(face, first.direction.high + second.direction.high));
    const float3 tangent = normalize(sphereSurfaceFaceToEarthFixed(face, faceChord.high));
    // The edge normal is tangent x radial. firstTangent points along the canonical edge.
    const float3 normal = normalize(cross(tangent, radial));
    return {radial, normalize(cross(radial, normal)), -normal};
}

// Levi-Civita transport along the shorter great circle between nearby unit directions.
float3 parallelTransportSphereSurfaceTangent(float3 tangent, float3 sourceRadial, float3 targetRadial) {
    return tangent - (sourceRadial + targetRadial) * (dot(tangent, targetRadial) / (1.0 + dot(sourceRadial, targetRadial)));
}

// Both callers use the same canonical edge frame. Matrix columns are images of the source basis.
float2x2 sphereSurfaceTransportToFrame(SphereSurfaceTangentFrame source, SphereSurfaceTangentFrame target) {
    const float3 first = parallelTransportSphereSurfaceTangent(source.firstTangent, source.radial, target.radial);
    const float3 second = parallelTransportSphereSurfaceTangent(source.secondTangent, source.radial, target.radial);
    return float2x2(dot(first, target.firstTangent), dot(second, target.firstTangent),
        dot(first, target.secondTangent), dot(second, target.secondTangent));
}
