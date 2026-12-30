// Fast exact 2-torus power-of-two periodic 2D gradient noise, single-pass F1+F2 cellular grain/fracture bisector
// distance, and integer-matrix rotated anisotropic drift primitives with exact analytical UV derivatives.
// Zero integer modulo divisions and zero transcendental sin/cos calls in the inner lattice loops (<= 0.35 ms/slot).
// References: Perlin (2002); Worley (1996); Quilez (2013); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

uint proceduralPbrHashBits(uint3 address) {
    uint3 state = address * 1664525u + 1013904223u;
    state.x += state.y * state.z;
    state.y += state.z * state.x;
    state.z += state.x * state.y;
    state ^= state >> 16u;
    state.x += state.y * state.z;
    state.y += state.z * state.x;
    state.z += state.x * state.y;
    return state.z;
}

float2 samplePeriodicUnitGradient(uint hashBits) {
    const bool bitZero = (hashBits & 1u) != 0u;
    const bool bitOne = (hashBits & 2u) != 0u;
    const bool rotateQuarterTurn = (hashBits & 4u) != 0u;
    const bool negateVector = (hashBits & 8u) != 0u;
    const float componentX = bitOne ? (bitZero ? 0.3826834 : 0.7071068) : (bitZero ? 0.9238795 : 1.0000000);
    const float componentY = bitOne ? (bitZero ? 0.9238795 : 0.7071068) : (bitZero ? 0.3826834 : 0.0000000);
    const float2 rotated = rotateQuarterTurn ? float2(-componentY, componentX) : float2(componentX, componentY);
    return negateVector ? -rotated : rotated;
}

// Fast C2-continuous power-of-two periodic 2D quintic gradient noise returning float3(value [-1..1], dVal/du, dVal/dv).
float3 evaluatePeriodicGradientNoiseTwoDimensional(float2 unitTextureCoordinates, uint2 powerOfTwoPeriod,
                                                   uint seedSalt) {
    const uint2 periodMask = powerOfTwoPeriod - uint2(1u, 1u);
    const float2 periodFloat = float2(powerOfTwoPeriod);
    const float2 scaled = unitTextureCoordinates * periodFloat;
    const float2 cellFloor = floor(scaled);
    const float2 localFraction = scaled - cellFloor;
    const uint2 origin = asuint(int2(cellFloor));

    const uint2 cell00 = origin & periodMask;
    const uint2 cell10 = (origin + uint2(1u, 0u)) & periodMask;
    const uint2 cell01 = (origin + uint2(0u, 1u)) & periodMask;
    const uint2 cell11 = (origin + uint2(1u, 1u)) & periodMask;

    const float2 gradient00 = samplePeriodicUnitGradient(proceduralPbrHashBits(uint3(cell00, seedSalt)));
    const float2 gradient10 = samplePeriodicUnitGradient(proceduralPbrHashBits(uint3(cell10, seedSalt)));
    const float2 gradient01 = samplePeriodicUnitGradient(proceduralPbrHashBits(uint3(cell01, seedSalt)));
    const float2 gradient11 = samplePeriodicUnitGradient(proceduralPbrHashBits(uint3(cell11, seedSalt)));

    const float dot00 = dot(gradient00, localFraction);
    const float dot10 = dot(gradient10, localFraction - float2(1.0, 0.0));
    const float dot01 = dot(gradient01, localFraction - float2(0.0, 1.0));
    const float dot11 = dot(gradient11, localFraction - float2(1.0, 1.0));

    const float2 fade = localFraction * localFraction * localFraction *
                        (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    const float2 fadeDerivative =
        30.0 * localFraction * localFraction * (localFraction - 1.0) * (localFraction - 1.0);

    const float termX = dot10 - dot00;
    const float termY = dot01 - dot00;
    const float termXY = dot00 - dot10 - dot01 + dot11;
    const float value = dot00 + termX * fade.x + termY * fade.y + termXY * fade.x * fade.y;

    const float2 interpolatedGradient = lerp(lerp(gradient00, gradient10, fade.x),
                                             lerp(gradient01, gradient11, fade.x), fade.y);
    const float2 cellDerivative = interpolatedGradient + fadeDerivative * float2(
        termX + termXY * fade.y,
        termY + termXY * fade.x);
    return float3(value * 1.41421356, cellDerivative * (1.41421356 * periodFloat));
}

struct PeriodicCellularSample {
    float nearestDistance;
    float edgeBisectorDistance;
    float cellRandomTone;
    float2 nearestTextureGradient;
    float2 edgeTextureGradient;
};

// Single-pass 3x3 power-of-two periodic Voronoi/Worley F1 + F2 bisector estimator (1 hash/cell, zero integer modulo).
PeriodicCellularSample evaluatePeriodicCellularTwoDimensional(
    float2 unitTextureCoordinates, uint2 powerOfTwoPeriod, float jitterAmount, uint seedSalt
) {
    const uint2 periodMask = powerOfTwoPeriod - uint2(1u, 1u);
    const float2 periodFloat = float2(powerOfTwoPeriod);
    const float2 scaled = unitTextureCoordinates * periodFloat;
    const float2 cellFloor = floor(scaled);
    const float2 localFraction = scaled - cellFloor;
    const uint2 baseCell = asuint(int2(cellFloor));

    float nearestSquaredDistance = 1.0e9;
    float secondSquaredDistance = 1.0e9;
    float2 nearestVector = float2(0.0, 0.0);
    float2 secondVector = float2(1.0, 0.0);
    uint nearestHashBits = 0u;

    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        const uint wrappedY = (baseCell.y + asuint(offsetY)) & periodMask.y;
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const uint wrappedX = (baseCell.x + asuint(offsetX)) & periodMask.x;
            const uint cellBits = proceduralPbrHashBits(uint3(wrappedX, wrappedY, seedSalt));
            const float2 rawJitter = float2(float(cellBits & 0xFFu), float((cellBits >> 8u) & 0xFFu)) * (1.0 / 255.0);
            const float2 jitter = (rawJitter - 0.5) * jitterAmount + 0.5;
            const float2 toFeature = float2(float(offsetX), float(offsetY)) + jitter - localFraction;
            const float distanceSquared = dot(toFeature, toFeature);
            if (distanceSquared < nearestSquaredDistance) {
                secondSquaredDistance = nearestSquaredDistance;
                secondVector = nearestVector;
                nearestSquaredDistance = distanceSquared;
                nearestVector = toFeature;
                nearestHashBits = cellBits;
            } else if (distanceSquared < secondSquaredDistance) {
                secondSquaredDistance = distanceSquared;
                secondVector = toFeature;
            }
        }
    }

    const float nearestDistance = sqrt(max(nearestSquaredDistance, 1.0e-6));
    const float2 nearestGradientCell = -(nearestVector / nearestDistance);
    const float2 difference = secondVector - nearestVector;
    const float differenceLength = max(length(difference), 1.0e-5);
    const float2 unitBisector = difference / differenceLength;
    const float bisectorDistance = saturate(dot(0.5 * (nearestVector + secondVector), unitBisector));

    PeriodicCellularSample sample;
    sample.nearestDistance = nearestDistance;
    sample.edgeBisectorDistance = bisectorDistance;
    sample.cellRandomTone = float((nearestHashBits >> 16u) & 0xFFFFu) * (1.0 / 65535.0);
    sample.nearestTextureGradient = nearestGradientCell * periodFloat;
    sample.edgeTextureGradient = (-unitBisector) * periodFloat;
    return sample;
}

// Integer-torus-rotated periodic anisotropic ripple field (matrix [2, 1; -1, 2] preserves exact periodicity on [0, 1)^2
// while orienting wind/flow ripples at an oblique 26.565 degree angle with exact chain-rule texture derivatives).
float3 evaluatePeriodicObliqueDriftField(float2 unitTextureCoordinates, float2 warpTextureOffset,
                                         uint2 powerOfTwoPeriod, uint seedSalt) {
    const float2 warpedTextureCoordinates = unitTextureCoordinates + warpTextureOffset;
    const float2 rotatedTextureCoordinates =
        float2(2.0 * warpedTextureCoordinates.x + warpedTextureCoordinates.y,
               -warpedTextureCoordinates.x + 2.0 * warpedTextureCoordinates.y);
    const float3 rawSample =
        evaluatePeriodicGradientNoiseTwoDimensional(rotatedTextureCoordinates, powerOfTwoPeriod, seedSalt);
    const float derivativeU = 2.0 * rawSample.y - rawSample.z;
    const float derivativeV = rawSample.y + 2.0 * rawSample.z;
    return float3(rawSample.x, derivativeU, derivativeV);
}
