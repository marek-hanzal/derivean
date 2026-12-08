#pragma once

bool containsSurfacePoint(float4 bounds, float2 point) {
    // The emitter computes shared boundaries identically. Half-open bounds give the camera one owner.
    return all(point >= bounds.xy) && all(point < bounds.zw);
}

void sampleCameraSubmergence(uint columnIndex, float3 cameraPositionMeters, float4 piece, float4 pieceHeights) {
    const SurfaceCellState column = surfaceStates[columnIndex];
    if (column.depthMomentumTemperature.x <= 0.0 || computeMobileLiquidFraction(column.enthalpyAndRates.w) <= 0.0) {
        return;
    }
    const uint materialIndex = min(uint(column.substrateAndMaterial.y + 0.5), 127u);
    if (materialTable[materialIndex].phaseThermalAndOptical.z < 0.5) {
        return;
    }

    const float2 extent = piece.zw - piece.xy;
    const float2 fraction = saturate(float2(
        (cameraPositionMeters.x - piece.x) / extent.x,
        (piece.w - cameraPositionMeters.z) / extent.y
    ));
    const float2 heightDeltasMeters = surfaceTriangleHeightDeltasMeters(pieceHeights, fraction);
    const float surfaceHeightMeters = pieceHeights.x + dot(heightDeltasMeters, fraction);
    const float submergenceMeters = surfaceHeightMeters - cameraPositionMeters.y;
    if (submergenceMeters > 0.0) {
        const float2 surfaceSlope = heightDeltasMeters / extent;
        CameraSubmergenceState submergence;
        submergence.depthMeters = submergenceMeters;
        submergence.materialIndex = float(materialIndex);
        submergence.temperatureKelvin = column.depthMomentumTemperature.w;
        submergence.padding = 0.0;
        // The render frame's axes are east, up and south.
        submergence.outwardSurfaceNormal = float4(normalize(float3(-surfaceSlope.x, 1.0, surfaceSlope.y)), 0.0);
        cameraSubmergenceState[0] = submergence;
    }
}
