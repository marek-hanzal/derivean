#pragma once

struct SurfaceGrainUniforms {
    float4 voxelLattice; // xy = anchor phase in voxel cells (east, minus north), z = voxels per meter, w = lattice mask
    float4 octaveTransforms[3]; // xy = wrapped noise phase, zw = cosine and sine of the octave rotation
    float4 octaveFrequencies; // xyz = noise cells per meter
};

float hash3ToUnit(float3 position) {
    float3 hashed = frac(position * float3(0.1031, 0.1030, 0.0973));
    hashed += dot(hashed, hashed.yxz + 33.33);
    return frac((hashed.x + hashed.y) * hashed.z);
}

// Each corner wraps in the noise lattice so the same cell and Hermite gradient are sampled
// on either side of an octave's periodic boundary.
float3 valueNoise2DWithGradient(float2 position, int mask) {
    const float2 fraction = frac(position);
    const int halfPeriod = (mask + 1) / 2;
    const int2 cell = int2(floor(position)) + halfPeriod;
    const int2 lower = (cell & mask) - halfPeriod;
    const int2 upper = ((cell + 1) & mask) - halfPeriod;
    const float2 blend = fraction * fraction * (3.0 - 2.0 * fraction);
    const float2 blendGradient = 6.0 * fraction * (1.0 - fraction);
    const float minimumCorner = hash3ToUnit(float3(lower.x, 0.0, lower.y));
    const float eastCorner = hash3ToUnit(float3(upper.x, 0.0, lower.y));
    const float northCorner = hash3ToUnit(float3(lower.x, 0.0, upper.y));
    const float oppositeCorner = hash3ToUnit(float3(upper.x, 0.0, upper.y));
    const float eastDifference = eastCorner - minimumCorner;
    const float northDifference = northCorner - minimumCorner;
    const float diagonalDifference = minimumCorner - eastCorner - northCorner + oppositeCorner;
    const float value = minimumCorner + eastDifference * blend.x + northDifference * blend.y +
        diagonalDifference * blend.x * blend.y;
    const float2 gradient = blendGradient * float2(
        eastDifference + diagonalDifference * blend.y, northDifference + diagonalDifference * blend.x
    );
    return float3(value, gradient.x, gradient.y);
}

float evaluateWorldAnchoredSurfaceGrain(
    float3 surfaceLocalPosition,
    float3 unitNormal,
    SurfaceGrainUniforms uniforms,
    out float organicMacroOut,
    out float2 microSlopeOut
) {
    // Per-voxel lattice tone, subtle bevel seams and sub-voxel mineral specks.
    const float3 localVoxelPosition = surfaceLocalPosition * uniforms.voxelLattice.z;
    const float3 voxelPosition = localVoxelPosition + float3(uniforms.voxelLattice.x, 0.0, uniforms.voxelLattice.y);
    const float3 voxelDerivatives = fwidth(localVoxelPosition);
    const float voxelFootprint = max(max(voxelDerivatives.x, voxelDerivatives.y), voxelDerivatives.z);
    const int latticeMask = int(uniforms.voxelLattice.w);
    float tone = 1.0;
    if (voxelFootprint < 0.70) {
        const int3 cube = int3(floor(voxelPosition)) & latticeMask;
        const float own = hash3ToUnit(float3(cube));
        const float3 fraction = frac(voxelPosition);
        const float3 within = min(fraction, 1.0 - fraction) + abs(unitNormal);
        const float seam = smoothstep(0.02, 0.11, min(min(within.x, within.y), within.z));
        const float voxelFade = 1.0 - smoothstep(0.16, 0.70, voxelFootprint);
        tone += voxelFade * ((own - 0.5) * 0.22 - (1.0 - seam) * 0.06);
    }
    if (voxelFootprint < 0.15) {
        // The quarter-voxel hash repeats twice within one wrapped voxel interval.
        const int speckLatticeMask = 2 * latticeMask + 1;
        const int3 speckCell = int3(floor(voxelPosition * 4.0)) & speckLatticeMask;
        const float coarse = hash3ToUnit(float3(speckCell));
        const float specks = (coarse - 0.5) * 0.65 + step(0.92, coarse) * 0.45 - step(coarse, 0.08) * 0.45;
        tone += specks * (1.0 - smoothstep(0.04, 0.15, voxelFootprint)) * 0.14;
    }

    // Nyquist-filtered organic mottling and rock micro-normals at 1.3 m, 7.5 m and 42 m.
    const float2 localPosition = surfaceLocalPosition.xz;
    const float2 localDerivatives = fwidth(localPosition);
    const float groundFootprintMeters = max(localDerivatives.x, localDerivatives.y);
    const float3 toneWeights = float3(0.14, 0.16, 0.14);
    const float3 organicWeights = float3(0.35, 0.55, 0.45);
    const float3 slopeWeights = float3(0.28, 0.24, 0.18);
    float organicMacro = 0.5;
    float2 microSlope = float2(0.0, 0.0);
    [unroll]
    for (uint octave = 0u; octave < 3u; ++octave) {
        const float frequency = uniforms.octaveFrequencies[octave];
        const float footprint = groundFootprintMeters * frequency;
        if (footprint < 0.80) {
            const float4 transform = uniforms.octaveTransforms[octave];
            const float2 firstRotationRow = float2(transform.z, -transform.w);
            const float2 secondRotationRow = float2(transform.w, transform.z);
            const float2 rotatedPosition = float2(dot(firstRotationRow, localPosition), dot(secondRotationRow, localPosition));
            const float3 noiseSample = valueNoise2DWithGradient(rotatedPosition * frequency + transform.xy, latticeMask);
            const float weight = 1.0 - smoothstep(0.18, 0.80, footprint);
            tone += (noiseSample.x - 0.5) * toneWeights[octave] * weight;
            organicMacro += (noiseSample.x - 0.5) * organicWeights[octave] * weight;
            const float2 worldGradient = noiseSample.y * firstRotationRow + noiseSample.z * secondRotationRow;
            microSlope += worldGradient * (slopeWeights[octave] * weight);
        }
    }
    organicMacroOut = saturate(organicMacro);
    microSlopeOut = microSlope;
    return clamp(tone, 0.62, 1.38);
}
