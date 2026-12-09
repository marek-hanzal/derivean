#pragma once

float evaluateSurfaceVoxelGrid(float2 faceCoordinates) {
    const float2 horizontalGradient = ddx(faceCoordinates);
    const float2 verticalGradient = ddy(faceCoordinates);
    const float2 cellsPerPixel = sqrt(horizontalGradient * horizontalGradient + verticalGradient * verticalGradient);
    const float2 cellFraction = frac(faceCoordinates);
    const float2 distanceInCells = min(cellFraction, 1.0 - cellFraction);
    const float2 distanceInPixels = distanceInCells / max(cellsPerPixel, 1e-5);

    // Keep the stroke near one screen pixel and fade each axis before its cells become too dense.
    const float2 stroke = 1.0 - smoothstep(0.25, 0.95, distanceInPixels);
    const float2 separation = 1.0 - smoothstep(0.16, 0.36, cellsPerPixel);
    const float2 coverage = stroke * separation;
    return max(coverage.x, coverage.y);
}
