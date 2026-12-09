#pragma once

// Integer lattice hash from ancient/original's Common.slang. See rendering credits.
float surfaceGrainHash(int3 cell) {
    const uint3 coordinates = asuint(cell);
    uint hash = coordinates.x * 374761393u + coordinates.y * 668265263u + coordinates.z * 2147483647u;
    hash = (hash ^ (hash >> 13u)) * 1274126177u;
    return float(hash ^ (hash >> 16u)) * (1.0 / 4294967296.0);
}

float sampleSurfaceGrain(float3 relativeMeters, int3 anchorWholeMeters, int cellsPerMeter, float pixelSpanMeters) {
    const float footprint = pixelSpanMeters * float(cellsPerMeter);
    // Fade an octave out before projecting more than half of a grain into one pixel.
    const float weight = 1.0 - smoothstep(0.20, 0.50, footprint);
    if (weight <= 0.0) return 0.0;

    const float3 coordinate = relativeMeters * float(cellsPerMeter);
    const int3 cell = anchorWholeMeters * cellsPerMeter + int3(floor(coordinate));
    const float3 fraction = frac(coordinate);
    const float3 blend = fraction * fraction * (3.0 - 2.0 * fraction);

    const float nearBottom = lerp(surfaceGrainHash(cell), surfaceGrainHash(cell + int3(1, 0, 0)), blend.x);
    const float nearTop = lerp(surfaceGrainHash(cell + int3(0, 1, 0)), surfaceGrainHash(cell + int3(1, 1, 0)), blend.x);
    const float farBottom = lerp(surfaceGrainHash(cell + int3(0, 0, 1)), surfaceGrainHash(cell + int3(1, 0, 1)), blend.x);
    const float farTop = lerp(surfaceGrainHash(cell + int3(0, 1, 1)), surfaceGrainHash(cell + int3(1, 1, 1)), blend.x);
    return (lerp(lerp(nearBottom, nearTop, blend.y), lerp(farBottom, farTop, blend.y), blend.z) - 0.5) * weight;
}

float surfaceGrainGain(float3 relativeMeters, int3 anchorWholeMeters) {
    const float pixelSpanMeters = max(length(ddx(relativeMeters)), length(ddy(relativeMeters)));
    const float mottling = sampleSurfaceGrain(relativeMeters, anchorWholeMeters, 1, pixelSpanMeters);
    const float specks = sampleSurfaceGrain(relativeMeters, anchorWholeMeters, 4, pixelSpanMeters);
    return 1.0 + 0.18 * mottling + 0.13 * specks;
}
