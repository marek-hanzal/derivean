struct SurfaceVertexUniforms {
    float4x4 viewProjectionMatrix;
    uint maximumQuadCapacity;
    uint reservedPadding0;
    uint reservedPadding1;
    uint reservedPadding2;
};

// 64-byte surface quad. Bounds are (min east, min south, max east, max south).
// Top corners are SW, SE, NE, NW. Riser corners are bottom left, bottom right, top right, top left.
struct SurfaceRenderQuad {
    float4 boundsAndExtents;
    float4 cornerHeights;
    float4 cornerTemperatures;
    uint4 normalsAndMeta; // x/y = two packed normals each, z = smooth factor bits, w = face/material/occlusion
};

uint surfaceQuadCornerIndex(uint vertexIdentifier) {
    static const uint triangleCorners[6] = {0u, 1u, 2u, 0u, 2u, 3u};
    return triangleCorners[vertexIdentifier % 6u];
}

uint surfaceQuadFaceSlot(SurfaceRenderQuad quad) {
    return (quad.normalsAndMeta.w >> 8u) & 7u;
}

float3 surfaceQuadVertexPosition(SurfaceRenderQuad quad, uint faceSlot, uint corner) {
    const float minimumEast = quad.boundsAndExtents.x;
    const float minimumSouth = quad.boundsAndExtents.y;
    const float maximumEast = quad.boundsAndExtents.z;
    const float maximumSouth = quad.boundsAndExtents.w;
    const float height = quad.cornerHeights[corner];
    const bool left = corner == 0u || corner == 3u;
    const bool south = corner < 2u;
    if (faceSlot == 1u) { // East wall
        return float3(maximumEast, height, left ? maximumSouth : minimumSouth);
    }
    if (faceSlot == 2u) { // West wall
        return float3(minimumEast, height, left ? minimumSouth : maximumSouth);
    }
    if (faceSlot == 3u) { // North wall
        return float3(left ? maximumEast : minimumEast, height, minimumSouth);
    }
    if (faceSlot == 4u) { // South wall
        return float3(left ? minimumEast : maximumEast, height, maximumSouth);
    }
    return float3(left ? minimumEast : maximumEast, height, south ? maximumSouth : minimumSouth);
}
