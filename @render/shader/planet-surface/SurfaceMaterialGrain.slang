#pragma once

// Integer lattice hash from ancient/original's Common.slang. See rendering credits.
float surfaceGrainHash(uint2 cell) {
    uint hash = cell.x * 374761393u + cell.y * 668265263u;
    hash = (hash ^ (hash >> 13u)) * 1274126177u;
    return float(hash ^ (hash >> 16u)) * (1.0 / 4294967296.0);
}

float surfaceCellGain(float2 chartMeters, uint3 surfaceGrid) {
    const float2 cellCoordinates = chartMeters * float(surfaceGrid.z);
    const float footprint = max(length(ddx(cellCoordinates)), length(ddy(cellCoordinates)));
    // Suppress unresolved cells before they can flicker as the camera moves.
    const float weight = 1.0 - smoothstep(0.35, 0.80, footprint);
    if (weight <= 0.0) return 1.0;

    const uint2 cell = surfaceGrid.xy + asuint(int2(floor(cellCoordinates)));
    return 1.0 + 0.18 * (surfaceGrainHash(cell) - 0.5) * weight;
}
