// Rebase-invariant C2-continuous 3D quintic gradient noise (Perlin 2002; Jarzynski & Olano 2020) and non-periodic 1D
// stratigraphic bedding profiles with exact analytical spatial derivatives. Zero texture fetches (docs/credits.md).
#pragma once

// Three-dimensional permuted congruential hash from Jarzynski & Olano (2020), see docs/credits.md.
uint surfaceGrainHashBits(uint3 address) {
    uint3 value = address * 1664525u + 1013904223u;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    value ^= value >> 16u;
    value.x += value.y * value.z;
    value.y += value.z * value.x;
    value.z += value.x * value.y;
    return value.z;
}

float surfaceGrainHash(uint3 address) {
    return float(surfaceGrainHashBits(address) >> 8u) * (1.0 / 16777216.0);
}

static const float3 perlinThreeDimensionalUnitGradients[16] = {
    float3(0.7071068, 0.7071068, 0.0),  float3(-0.7071068, 0.7071068, 0.0),
    float3(0.7071068, -0.7071068, 0.0), float3(-0.7071068, -0.7071068, 0.0),
    float3(0.7071068, 0.0, 0.7071068),  float3(-0.7071068, 0.0, 0.7071068),
    float3(0.7071068, 0.0, -0.7071068), float3(-0.7071068, 0.0, -0.7071068),
    float3(0.0, 0.7071068, 0.7071068),  float3(0.0, -0.7071068, 0.7071068),
    float3(0.0, 0.7071068, -0.7071068), float3(0.0, -0.7071068, -0.7071068),
    float3(0.5773503, 0.5773503, 0.5773503),   float3(-0.5773503, 0.5773503, -0.5773503),
    float3(-0.5773503, -0.5773503, 0.5773503), float3(0.5773503, -0.5773503, -0.5773503),
};

float3 samplePerlinUnitGradientThreeDimensional(uint3 latticeCell) {
    return perlinThreeDimensionalUnitGradients[surfaceGrainHashBits(latticeCell) & 15u];
}

// Analytical value (x) and exact spatial derivative (yzw) of C2-continuous 3D quintic gradient noise (Perlin 2002).
float4 evaluateQuinticGradientNoiseThreeDimensional(uint3 baseCell, float3 cellOffset) {
    const float3 offsetFloor = floor(cellOffset);
    const uint3 origin = baseCell + asuint(int3(offsetFloor));
    const float3 localFraction = cellOffset - offsetFloor;

    const float3 gradient000 = samplePerlinUnitGradientThreeDimensional(origin);
    const float3 gradient100 = samplePerlinUnitGradientThreeDimensional(origin + uint3(1u, 0u, 0u));
    const float3 gradient010 = samplePerlinUnitGradientThreeDimensional(origin + uint3(0u, 1u, 0u));
    const float3 gradient110 = samplePerlinUnitGradientThreeDimensional(origin + uint3(1u, 1u, 0u));
    const float3 gradient001 = samplePerlinUnitGradientThreeDimensional(origin + uint3(0u, 0u, 1u));
    const float3 gradient101 = samplePerlinUnitGradientThreeDimensional(origin + uint3(1u, 0u, 1u));
    const float3 gradient011 = samplePerlinUnitGradientThreeDimensional(origin + uint3(0u, 1u, 1u));
    const float3 gradient111 = samplePerlinUnitGradientThreeDimensional(origin + uint3(1u, 1u, 1u));

    const float dot000 = dot(gradient000, localFraction);
    const float dot100 = dot(gradient100, localFraction - float3(1.0, 0.0, 0.0));
    const float dot010 = dot(gradient010, localFraction - float3(0.0, 1.0, 0.0));
    const float dot110 = dot(gradient110, localFraction - float3(1.0, 1.0, 0.0));
    const float dot001 = dot(gradient001, localFraction - float3(0.0, 0.0, 1.0));
    const float dot101 = dot(gradient101, localFraction - float3(1.0, 0.0, 1.0));
    const float dot011 = dot(gradient011, localFraction - float3(0.0, 1.0, 1.0));
    const float dot111 = dot(gradient111, localFraction - float3(1.0, 1.0, 1.0));

    const float3 fade = localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float3 fadeDerivative = 30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);

    const float termX = dot100 - dot000;
    const float termY = dot010 - dot000;
    const float termZ = dot001 - dot000;
    const float termXY = dot000 - dot100 - dot010 + dot110;
    const float termYZ = dot000 - dot010 - dot001 + dot011;
    const float termZX = dot000 - dot100 - dot001 + dot101;
    const float termXYZ = -dot000 + dot100 + dot010 - dot110 + dot001 - dot101 - dot011 + dot111;

    const float value = dot000 + termX * fade.x + termY * fade.y + termZ * fade.z +
                        termXY * fade.x * fade.y + termYZ * fade.y * fade.z + termZX * fade.z * fade.x +
                        termXYZ * fade.x * fade.y * fade.z;
    const float3 interpolatedGradient = lerp(
        lerp(lerp(gradient000, gradient100, fade.x), lerp(gradient010, gradient110, fade.x), fade.y),
        lerp(lerp(gradient001, gradient101, fade.x), lerp(gradient011, gradient111, fade.x), fade.y), fade.z);
    const float3 derivative = interpolatedGradient + fadeDerivative * float3(
        termX + termXY * fade.y + termZX * fade.z + termXYZ * fade.y * fade.z,
        termY + termYZ * fade.z + termXY * fade.x + termXYZ * fade.z * fade.x,
        termZ + termZX * fade.x + termYZ * fade.y + termXYZ * fade.x * fade.y);
    return float4(value, derivative);
}

// Fast C1-continuous signed [-1, 1] scalar 3D value noise (zero gradient vectors or spatial derivatives).
float evaluateScalarValueNoiseThreeDimensional(uint3 baseCell, float3 cellOffset) {
    const float3 offsetFloor = floor(cellOffset);
    const uint3 origin = baseCell + asuint(int3(offsetFloor));
    const float3 localFraction = cellOffset - offsetFloor;
    const float3 fade = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float value000 = surfaceGrainHash(origin);
    const float value100 = surfaceGrainHash(origin + uint3(1u, 0u, 0u));
    const float value010 = surfaceGrainHash(origin + uint3(0u, 1u, 0u));
    const float value110 = surfaceGrainHash(origin + uint3(1u, 1u, 0u));
    const float value001 = surfaceGrainHash(origin + uint3(0u, 0u, 1u));
    const float value101 = surfaceGrainHash(origin + uint3(1u, 0u, 1u));
    const float value011 = surfaceGrainHash(origin + uint3(0u, 1u, 1u));
    const float value111 = surfaceGrainHash(origin + uint3(1u, 1u, 1u));

    const float sliceFront = lerp(lerp(value000, value100, fade.x), lerp(value010, value110, fade.x), fade.y);
    const float sliceBack = lerp(lerp(value001, value101, fade.x), lerp(value011, value111, fade.x), fade.y);
    return lerp(sliceFront, sliceBack, fade.z) * 2.0 - 1.0;
}

// Fast C1-continuous signed [-1, 1] scalar 2D value noise (4 corner hashes vs 8 for 3D).
float evaluateScalarValueNoiseTwoDimensional(uint2 baseCell, float2 cellOffset, uint planeSalt) {
    const float2 offsetFloor = floor(cellOffset);
    const uint2 origin = baseCell + asuint(int2(offsetFloor));
    const float2 localFraction = cellOffset - offsetFloor;
    const float2 fade = localFraction * localFraction * (3.0 - 2.0 * localFraction);

    const float value00 = surfaceGrainHash(uint3(origin.x, planeSalt, origin.y));
    const float value10 = surfaceGrainHash(uint3(origin.x + 1u, planeSalt, origin.y));
    const float value01 = surfaceGrainHash(uint3(origin.x, planeSalt, origin.y + 1u));
    const float value11 = surfaceGrainHash(uint3(origin.x + 1u, planeSalt, origin.y + 1u));
    return lerp(lerp(value00, value10, fade.x), lerp(value01, value11, fade.x), fade.y) * 2.0 - 1.0;
}

// Exact dyadic rational coordinate split preserves bit-identical noise phase across uint32 chart origin rebases.
float4 evaluateRebaseInvariantOctaveThreeDimensional(uint3 biasedVoxelCell, float3 voxelFraction, uint numerator,
                                                     uint shiftBits, uint3 seedSalt) {
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseDenominator = 1.0 / float(1u << shiftBits);
    const uint3 quotient = biasedVoxelCell >> shiftBits;
    const uint3 remainder = biasedVoxelCell & remainderMask;
    const uint3 scaledRemainder = remainder * numerator;
    const uint3 baseCell = quotient * numerator + (scaledRemainder >> shiftBits) + seedSalt;
    const float3 offset = float3(scaledRemainder & remainderMask) * inverseDenominator +
                          voxelFraction * (float(numerator) * inverseDenominator);
    return evaluateQuinticGradientNoiseThreeDimensional(baseCell, offset);
}

// Value-only rebase-invariant 3D octave (zero analytical gradient or derivative computation).
float evaluateRebaseInvariantScalarOctaveThreeDimensional(uint3 biasedVoxelCell, float3 voxelFraction, uint numerator,
                                                          uint shiftBits, uint3 seedSalt) {
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseDenominator = 1.0 / float(1u << shiftBits);
    const uint3 quotient = biasedVoxelCell >> shiftBits;
    const uint3 remainder = biasedVoxelCell & remainderMask;
    const uint3 scaledRemainder = remainder * numerator;
    const uint3 baseCell = quotient * numerator + (scaledRemainder >> shiftBits) + seedSalt;
    const float3 offset = float3(scaledRemainder & remainderMask) * inverseDenominator +
                          voxelFraction * (float(numerator) * inverseDenominator);
    return evaluateScalarValueNoiseThreeDimensional(baseCell, offset);
}

// Non-periodic C2-continuous 1D quintic stratigraphic bed value (x) and vertical ledge slope derivative (y).
float2 evaluateStratigraphicBedProfileOneDimensional(float elevationMeters, float wavelengthMeters, uint layerSalt) {
    const float scaledElevation = elevationMeters / wavelengthMeters;
    const float layerFloor = floor(scaledElevation);
    const float localFraction = scaledElevation - layerFloor;
    const uint baseLayer = asuint(int(layerFloor) + 0x20000000);
    const float lowerValue = surfaceGrainHash(uint3(baseLayer, layerSalt, 193u)) * 2.0 - 1.0;
    const float upperValue = surfaceGrainHash(uint3(baseLayer + 1u, layerSalt, 193u)) * 2.0 - 1.0;
    const float fade = localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float fadeDerivative = 30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);
    return float2(lerp(lowerValue, upperValue, fade), (upperValue - lowerValue) * fadeDerivative / wavelengthMeters);
}
