#include "world/OrbitalPlayerArrow.slang"
#include "world/OrbitalPlayerMarkerVertex.slang"
#include "world/PlanetGlobeGeometry.slang"

#include "world/OrbitalGlobeRayVisibility.slang"

struct OrbitalPlayerMarkerUniforms {
    float4x4 viewProjectionMatrix;
    float4 playerDirectionAndDisplayScale;
    float4 playerHeading;
    float4 radiusReferenceDepthAndReliefScale;
    float4 cameraPosition;
    uint4 triangleFirstVertexAndSubdivision;
    uint4 viewportSizeAndBoundsCount;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<OrbitalPlayerMarkerUniforms> uniforms : register(b0, space1);
StructuredBuffer<PlanetGlobeVertex> globeVertices : register(t0, space0);
StructuredBuffer<PlanetCellState> planetCells : register(t1, space0);
StructuredBuffer<OrbitalGlobeBoundsNode> globeBounds : register(t2, space0);
#else
ConstantBuffer<OrbitalPlayerMarkerUniforms> uniforms;
StructuredBuffer<PlanetGlobeVertex> globeVertices;
StructuredBuffer<PlanetCellState> planetCells;
StructuredBuffer<OrbitalGlobeBoundsNode> globeBounds;
#endif

struct GlobeSourceTriangle {
    float3 firstDirection;
    float3 secondDirection;
    float3 thirdDirection;
    float3 cornerElevations;
};

GlobeSourceTriangle readGlobeSourceTriangle(uint firstVertex) {
    const PlanetGlobeVertex first = globeVertices[firstVertex];
    const PlanetGlobeVertex second = globeVertices[firstVertex + 1u];
    const PlanetGlobeVertex third = globeVertices[firstVertex + 2u];
    const float referenceDepthMeters = uniforms.radiusReferenceDepthAndReliefScale.y;
    GlobeSourceTriangle source;
    source.firstDirection = first.directionAndFlatMapLongitude.xyz;
    source.secondDirection = second.directionAndFlatMapLongitude.xyz;
    source.thirdDirection = third.directionAndFlatMapLongitude.xyz;
    source.cornerElevations = float3(
        computePlanetGlobeElevationOffsetMeters(planetCells[first.cellIndex], referenceDepthMeters),
        computePlanetGlobeElevationOffsetMeters(planetCells[second.cellIndex], referenceDepthMeters),
        computePlanetGlobeElevationOffsetMeters(planetCells[third.cellIndex], referenceDepthMeters)
    );
    return source;
}

void readGlobeSubdivisionVertex(
    GlobeSourceTriangle source, uint vertexIndex, uint subdivision, out float3 direction, out float3 position
) {
    uint secondCorner;
    uint thirdCorner;
    decodeBarycentricSubdivisionVertex(vertexIndex, subdivision, secondCorner, thirdCorner);
    const float3 weights =
        float3(subdivision - secondCorner - thirdCorner, secondCorner, thirdCorner) / float(subdivision);
    direction = normalize(
        weights.x * source.firstDirection + weights.y * source.secondDirection + weights.z * source.thirdDirection
    );
    const float elevation = weights.x * source.cornerElevations.x + weights.y * source.cornerElevations.y +
        weights.z * source.cornerElevations.z;
    position = computeOrbitalGlobePosition(
        direction, elevation, uniforms.radiusReferenceDepthAndReliefScale.x, uniforms.radiusReferenceDepthAndReliefScale.z
    );
}

uint readMarkerTriangle(float3 playerDirection, out float3 first, out float3 second, out float3 third) {
    const uint subdivision = uniforms.triangleFirstVertexAndSubdivision.y;
    const GlobeSourceTriangle source = readGlobeSourceTriangle(uniforms.triangleFirstVertexAndSubdivision.x);
    float bestMinimumWeight = -1.0e30;
    uint selectedTriangle = 0u;
    first = float3(0.0);
    second = float3(0.0);
    third = float3(0.0);
    for (uint triangle = 0u; triangle < subdivision * subdivision; ++triangle) {
        float3 firstDirection;
        float3 secondDirection;
        float3 thirdDirection;
        float3 firstPosition;
        float3 secondPosition;
        float3 thirdPosition;
        readGlobeSubdivisionVertex(source, triangle * 3u, subdivision, firstDirection, firstPosition);
        readGlobeSubdivisionVertex(source, triangle * 3u + 1u, subdivision, secondDirection, secondPosition);
        readGlobeSubdivisionVertex(source, triangle * 3u + 2u, subdivision, thirdDirection, thirdPosition);
        // Positive radial scaling leaves the triangle's cone unchanged.
        const float3 signedVolumes = float3(
            dot(playerDirection, cross(secondDirection, thirdDirection)),
            dot(playerDirection, cross(thirdDirection, firstDirection)),
            dot(playerDirection, cross(firstDirection, secondDirection))
        );
        const float minimumWeight = min(min(signedVolumes.x, signedVolumes.y), signedVolumes.z);
        if (minimumWeight > bestMinimumWeight) {
            bestMinimumWeight = minimumWeight;
            selectedTriangle = triangle;
            first = firstPosition;
            second = secondPosition;
            third = thirdPosition;
        }
    }
    return selectedTriangle;
}

bool orbitalGlobeOccludesMarker(float3 markerPosition, uint anchorSubdivisionTriangle) {
    const float3 toCamera = uniforms.cameraPosition.xyz - markerPosition;
    const float maximumDistance = length(toCamera);
    const float3 direction = toCamera / maximumDistance;
    const uint nodeCount = uniforms.viewportSizeAndBoundsCount.z;
    const uint subdivision = uniforms.triangleFirstVertexAndSubdivision.y;
    for (uint nodeIndex = 0u; nodeIndex < nodeCount;) {
        const OrbitalGlobeBoundsNode bounds = globeBounds[nodeIndex];
        if (!sightLineOverlapsGlobeBounds(
                bounds, markerPosition, direction, maximumDistance, uniforms.radiusReferenceDepthAndReliefScale.x
            )) {
            nodeIndex = bounds.subtreeEnd;
            continue;
        }
        ++nodeIndex;
        if (bounds.firstTriangleVertex == 0xffffffffu) {
            continue;
        }
        const GlobeSourceTriangle source = readGlobeSourceTriangle(bounds.firstTriangleVertex);
        for (uint triangle = 0u; triangle < subdivision * subdivision; ++triangle) {
            // The anchor face cannot block the ray at its origin, even at very shallow angles.
            if (bounds.firstTriangleVertex == uniforms.triangleFirstVertexAndSubdivision.x &&
                triangle == anchorSubdivisionTriangle) {
                continue;
            }
            float3 unusedDirection;
            float3 first;
            float3 second;
            float3 third;
            readGlobeSubdivisionVertex(source, triangle * 3u, subdivision, unusedDirection, first);
            readGlobeSubdivisionVertex(source, triangle * 3u + 1u, subdivision, unusedDirection, second);
            readGlobeSubdivisionVertex(source, triangle * 3u + 2u, subdivision, unusedDirection, third);
            if (globeTriangleCrossesSightLine(first, second, third, markerPosition, direction, maximumDistance)) {
                return true;
            }
        }
    }
    return false;
}

[shader("vertex")]
MarkerVertex vsMain(uint vertexIdentifier : SV_VertexID) {
    MarkerVertex output = (MarkerVertex)0;
    output.clipPosition = float4(0.0, 0.0, -1.0, 1.0);
    const float2 viewportPixels = max(float2(uniforms.viewportSizeAndBoundsCount.xy), float2(1.0));
    const float3 playerDirection = uniforms.playerDirectionAndDisplayScale.xyz;
    float3 firstCorner;
    float3 secondCorner;
    float3 thirdCorner;
    const uint anchorSubdivisionTriangle = readMarkerTriangle(playerDirection, firstCorner, secondCorner, thirdCorner);
    const float3 normal = cross(secondCorner - firstCorner, thirdCorner - firstCorner);
    const float projectedNormal = dot(normal, playerDirection);
    if (abs(projectedNormal) < 1.0e-9) {
        return output;
    }
    const float markerRadius = dot(normal, firstCorner) / projectedNormal;
    const float3 markerPosition = playerDirection * markerRadius;
    const float4 centerClip = mul(uniforms.viewProjectionMatrix, float4(markerPosition, 1.0));
    const float displayPixelScale = uniforms.playerDirectionAndDisplayScale.w;
    const float markerHalfExtentPixels = orbitalPlayerArrowExtentPixels * displayPixelScale;
    const float2 pixelToNormalizedDeviceScale = float2(2.0, -2.0) / viewportPixels;
    const float2 normalizedDeviceHalfExtent = markerHalfExtentPixels * abs(pixelToNormalizedDeviceScale);
    // Let the rasterizer clip a partially visible quad, even when its center is offscreen.
    if (centerClip.w <= 0.0 || centerClip.z < 0.0 || centerClip.z > centerClip.w ||
        any(abs(centerClip.xy) > centerClip.w * (1.0 + normalizedDeviceHalfExtent)) ||
        orbitalGlobeOccludesMarker(markerPosition, anchorSubdivisionTriangle)) {
        return output;
    }

    const float4 headingClip = mul(uniforms.viewProjectionMatrix, float4(uniforms.playerHeading.xyz, 0.0));
    const float2 projectedHeading =
        (headingClip.xy - centerClip.xy * (headingClip.w / centerClip.w)) * viewportPixels * float2(1.0, -1.0);
    output.headingPixels = dot(projectedHeading, projectedHeading) > 1.0e-8 ? projectedHeading : float2(0.0, -1.0);
    output.displayPixelScale = displayPixelScale;

    const float2 quadCorner = float2(
        vertexIdentifier == 1u || vertexIdentifier == 2u || vertexIdentifier == 4u ? 1.0 : -1.0,
        vertexIdentifier == 2u || vertexIdentifier == 4u || vertexIdentifier == 5u ? 1.0 : -1.0
    );
    output.offsetPixels = quadCorner * markerHalfExtentPixels;
    output.clipPosition = float4(
        centerClip.xy + output.offsetPixels * pixelToNormalizedDeviceScale * centerClip.w,
        0.5 * centerClip.w, centerClip.w
    );
    return output;
}
