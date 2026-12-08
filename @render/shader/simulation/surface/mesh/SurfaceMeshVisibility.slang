#pragma once

static const uint reversedZNearPlaneIndex = 4u;

bool rejectSurfaceMeshSidePlanes(float4 columnBounds, float3 cameraPosition, bool ownsCameraColumn, bool shadowPass) {
    const float minimumEastMeters = columnBounds.x;
    const float minimumWorldSouthMeters = columnBounds.y;
    const float maximumEastMeters = columnBounds.z;
    const float maximumWorldSouthMeters = columnBounds.w;

    // The camera column can lie behind a frustum plane even while the viewer is underwater.
    if (!ownsCameraColumn) {
        // Stage 1 fast reject against purely vertical frustum planes (|plane.y| <= 1e-5).
        [unroll]
        for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
            float4 plane = uniforms.frustumPlanes[planeIndex];
            if (!shadowPass && planeIndex == reversedZNearPlaneIndex) {
                // The exact test restores the original near plane for other materials.
                plane.w = -dot(plane.xyz, cameraPosition);
            }
            if (abs(plane.y) <= 1.0e-5) {
                const float extremeEast = (plane.x >= 0.0) ? maximumEastMeters : minimumEastMeters;
                const float extremeSouth = (plane.z >= 0.0) ? maximumWorldSouthMeters : minimumWorldSouthMeters;
                if (plane.x * extremeEast + plane.z * extremeSouth + plane.w < -1.0e-4) {
                    return true;
                }
            }
        }
    }
    return false;
}

bool rejectSurfaceMeshBounds(
    float4 columnBounds, float columnMinHeightMeters, float cellMaxTopHeight, float3 cameraPosition, bool isWater, bool shadowPass
) {
    const float minimumEastMeters = columnBounds.x;
    const float minimumWorldSouthMeters = columnBounds.y;
    const float maximumEastMeters = columnBounds.z;
    const float maximumWorldSouthMeters = columnBounds.w;

    // Stage 2 exact 3D AABB frustum test enclosing the quad corners and every emitted vertical riser.
    const float3 columnAabbMin = float3(minimumEastMeters, columnMinHeightMeters, minimumWorldSouthMeters);
    const float3 columnAabbMax = float3(maximumEastMeters, cellMaxTopHeight, maximumWorldSouthMeters);
    [unroll]
    for (uint planeIndex = 0u; planeIndex < 6u; ++planeIndex) {
        float4 plane = uniforms.frustumPlanes[planeIndex];
        if (!shadowPass && planeIndex == reversedZNearPlaneIndex &&
            isWater) {
            // Keep the water interface inside the standard near plane. The local color projection
            // gives these fragments their own depth so closer water can occlude farther faces.
            plane.w = -dot(plane.xyz, cameraPosition);
        }
        const float3 positiveCorner = float3(
            (plane.x >= 0.0) ? columnAabbMax.x : columnAabbMin.x,
            (plane.y >= 0.0) ? columnAabbMax.y : columnAabbMin.y,
            (plane.z >= 0.0) ? columnAabbMax.z : columnAabbMin.z
        );
        if (dot(plane.xyz, positiveCorner) + plane.w < -1.0e-4) {
            return true;
        }
    }
    return false;
}
