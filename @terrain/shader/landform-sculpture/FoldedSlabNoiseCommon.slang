// Pure mathematical deterministic 2D noise, isotropic 2D Simplex noise with exact analytical gradients
// (Perlin 2001; Gustavson 2012), non-folding gradient-damped eroded multifractal (de Carpentier 2009),
// non-periodic downslope line-integral concave chutes (Cabral & Leedom 1993), and smooth extrema (Quilez 2013).
// Strictly physical-geometric mechanisms — zero named geological entities, zero Voronoi/Worley cells.
#pragma once

uint hashSculptureUnsigned(uint value) {
    uint state = value * 747796405u + 2891336453u;
    uint word = ((state >> ((state >> 28u) + 4u)) ^ state) * 277803737u;
    return (word >> 22u) ^ word;
}

float hashLatticeCellUnit(int2 cellCoordinate, uint seedSalt) {
    const uint mixed = hashSculptureUnsigned(uint(cellCoordinate.x) ^ seedSalt) ^
                       (hashSculptureUnsigned(uint(cellCoordinate.y) * 374761393u + seedSalt));
    return float(hashSculptureUnsigned(mixed) & 0x00FFFFFFu) * (1.0 / 16777215.0);
}

float2 hashLatticeCellUnitPair(int2 cellCoordinate, uint seedSalt) {
    const uint firstHash = hashSculptureUnsigned(
        uint(cellCoordinate.x) * 1664525u ^ uint(cellCoordinate.y) * 1013904223u ^ seedSalt);
    const uint secondHash = hashSculptureUnsigned(firstHash ^ 0x9E3779B9u);
    return float2(float(firstHash & 0x00FFFFFFu) * (1.0 / 16777215.0),
                  float(secondHash & 0x00FFFFFFu) * (1.0 / 16777215.0));
}

float evaluateQuinticInterpolationWeight(float fraction) {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

float evaluateSmoothMaximum(float firstValue, float secondValue, float smoothingRadius) {
    const float safeRadius = max(smoothingRadius, 1.0e-4);
    const float blendFraction = saturate(0.5 + 0.5 * (secondValue - firstValue) / safeRadius);
    return lerp(firstValue, secondValue, blendFraction) + safeRadius * blendFraction * (1.0 - blendFraction);
}

// Non-negative smooth maximum whose smoothing radius tapers smoothly to zero when both operands approach zero,
// preventing phantom constant elevation offsets across flat outer plains.
float evaluateSmoothMaximumZeroPreserving(float firstValue, float secondValue, float smoothingRadius) {
    const float dominantValue = max(firstValue, secondValue);
    if (dominantValue <= 1.0e-5) {
        return 0.0;
    }
    const float scaledRadius = smoothingRadius * smoothstep(0.0, max(smoothingRadius * 1.65, 1.0e-4), dominantValue);
    if (scaledRadius <= 1.0e-5) {
        return dominantValue;
    }
    return evaluateSmoothMaximum(firstValue, secondValue, scaledRadius);
}

float evaluateSmoothMinimum(float firstValue, float secondValue, float smoothingRadius) {
    const float safeRadius = max(smoothingRadius, 1.0e-4);
    const float blendFraction = saturate(0.5 + 0.5 * (secondValue - firstValue) / safeRadius);
    return lerp(secondValue, firstValue, blendFraction) - safeRadius * blendFraction * (1.0 - blendFraction);
}

float evaluateSmoothRamp(float signedValue, float smoothness) {
    const float safeSmoothness = max(smoothness, 1.0e-4);
    return 0.5 * (signedValue + sqrt(signedValue * signedValue + safeSmoothness * safeSmoothness));
}

float evaluateBeveledAbsolute(float value, float bevelWidth) {
    return sqrt(value * value + bevelWidth * bevelWidth) - bevelWidth;
}

float evaluateSculptureValueNoise2D(float2 coordinates, uint seedSalt) {
    const float2 cellFloor = floor(coordinates);
    const int2 baseCell = int2(cellFloor);
    const float2 localFraction = coordinates - cellFloor;
    const float2 weights = float2(evaluateQuinticInterpolationWeight(localFraction.x),
                                  evaluateQuinticInterpolationWeight(localFraction.y));

    const float corner00 = hashLatticeCellUnit(baseCell + int2(0, 0), seedSalt) * 2.0 - 1.0;
    const float corner10 = hashLatticeCellUnit(baseCell + int2(1, 0), seedSalt) * 2.0 - 1.0;
    const float corner01 = hashLatticeCellUnit(baseCell + int2(0, 1), seedSalt) * 2.0 - 1.0;
    const float corner11 = hashLatticeCellUnit(baseCell + int2(1, 1), seedSalt) * 2.0 - 1.0;

    const float bottomRow = lerp(corner00, corner10, weights.x);
    const float topRow = lerp(corner01, corner11, weights.x);
    return lerp(bottomRow, topRow, weights.y);
}

float2 hashSimplexGradientUnit(int2 latticeCell, uint seedSalt) {
    const float angleRadians = hashLatticeCellUnit(latticeCell, seedSalt) * 6.283185307;
    return float2(cos(angleRadians), sin(angleRadians));
}

// Isotropic C2 2D Simplex gradient noise returning float3(value in [-1, 1], dValue/dx, dValue/dz).
float3 evaluateSimplexNoiseWithGradient2D(float2 coordinates, uint seedSalt) {
    static const float skewFactor = 0.366025403784;
    static const float unskewFactor = 0.211324865405;

    const float skewSum = (coordinates.x + coordinates.y) * skewFactor;
    const float2 cellFloor = floor(coordinates + float2(skewSum, skewSum));
    const int2 baseCell = int2(cellFloor);
    const float unskewSum = (cellFloor.x + cellFloor.y) * unskewFactor;
    const float2 offset0 = coordinates - cellFloor + float2(unskewSum, unskewSum);

    const int2 middleStep = (offset0.x > offset0.y) ? int2(1, 0) : int2(0, 1);
    const float2 offset1 = offset0 - float2(middleStep) + float2(unskewFactor, unskewFactor);
    const float2 offset2 = offset0 - float2(1.0 - 2.0 * unskewFactor, 1.0 - 2.0 * unskewFactor);

    const float2 gradient0 = hashSimplexGradientUnit(baseCell, seedSalt);
    const float2 gradient1 = hashSimplexGradientUnit(baseCell + middleStep, seedSalt);
    const float2 gradient2 = hashSimplexGradientUnit(baseCell + int2(1, 1), seedSalt);

    const float radius0 = max(0.5 - dot(offset0, offset0), 0.0);
    const float radius1 = max(0.5 - dot(offset1, offset1), 0.0);
    const float radius2 = max(0.5 - dot(offset2, offset2), 0.0);

    const float radius0Squared = radius0 * radius0;
    const float radius1Squared = radius1 * radius1;
    const float radius2Squared = radius2 * radius2;
    const float radius0Fourth = radius0Squared * radius0Squared;
    const float radius1Fourth = radius1Squared * radius1Squared;
    const float radius2Fourth = radius2Squared * radius2Squared;

    const float projection0 = dot(gradient0, offset0);
    const float projection1 = dot(gradient1, offset1);
    const float projection2 = dot(gradient2, offset2);

    const float rawValue = radius0Fourth * projection0 + radius1Fourth * projection1 + radius2Fourth * projection2;
    const float2 rawGradient =
        radius0Fourth * gradient0 - (8.0 * radius0Squared * radius0 * projection0) * offset0 +
        radius1Fourth * gradient1 - (8.0 * radius1Squared * radius1 * projection1) * offset1 +
        radius2Fourth * gradient2 - (8.0 * radius2Squared * radius2 * projection2) * offset2;

    static const float normalizationScale = 70.0;
    return float3(rawValue * normalizationScale, rawGradient * normalizationScale);
}

float evaluateSimplexFractalNoise2D(float2 coordinates, uint octaveCount, uint seedSalt) {
    float accumulator = 0.0;
    float amplitude = 0.5;
    float totalAmplitude = 0.0;
    float2 rotatedCoordinates = coordinates;
    [loop]
    for (uint octaveIndex = 0u; octaveIndex < octaveCount; ++octaveIndex) {
        accumulator +=
            amplitude * evaluateSimplexNoiseWithGradient2D(rotatedCoordinates, seedSalt + octaveIndex * 19349663u).x;
        totalAmplitude += amplitude;
        rotatedCoordinates = float2(rotatedCoordinates.x * 1.62 - rotatedCoordinates.y * 1.24,
                                    rotatedCoordinates.x * 1.24 + rotatedCoordinates.y * 1.62);
        amplitude *= 0.5;
    }
    return accumulator / max(totalAmplitude, 1.0e-5);
}

float evaluateSafeLandformNonNegativePower(float nonNegativeBase, float positiveExponent) {
    return nonNegativeBase <= 1.0e-7 ? 0.0 : pow(max(nonNegativeBase, 1.0e-7), positiveExponent);
}

// Non-folding gradient-damped band-limited eroded Simplex multifractal (zero Voronoi, zero swirls, zero spikes).
float3 evaluateErodedRidgedMultifractal2D(float2 domainMeters, float initialFrequencyPerMeter, uint octaveCount,
                                          float lacunarity, float gain, float ridgeBevel, float ridgeBlend,
                                          float derivativeWarpStrength, float slopeErosionDamping, uint seedSalt) {
    float elevationSum = 0.0;
    float amplitude = 0.55;
    float normalizationSum = 0.0;
    float2 derivativeAccumulator = float2(0.0, 0.0);

    static const float cosineRotate = 0.80;
    static const float sineRotate = 0.60;
    float2 octavePoint = domainMeters * initialFrequencyPerMeter;

    [loop]
    for (uint octaveIndex = 0u; octaveIndex < octaveCount; ++octaveIndex) {
        const float2 boundedWarp =
            derivativeAccumulator * rsqrt(1.0 + dot(derivativeAccumulator, derivativeAccumulator));
        const float2 warpedPoint = octavePoint + boundedWarp * derivativeWarpStrength;
        const float3 simplexSample =
            evaluateSimplexNoiseWithGradient2D(warpedPoint, seedSalt + octaveIndex * 2654435761u);

        const float signedValue = simplexSample.x;
        const float2 rawGradient = simplexSample.yz;

        const float safeBevel = max(ridgeBevel, 0.14);
        const float hyperbolicRoot = sqrt(signedValue * signedValue + safeBevel * safeBevel);
        const float ridgeSignal = saturate(1.0 - (hyperbolicRoot - safeBevel));
        const float2 ridgeGradient = -(signedValue / hyperbolicRoot) * rawGradient;

        const float smoothSignal = signedValue * 0.5 + 0.5;
        const float2 smoothGradient = rawGradient * 0.5;

        const float blendedSignal = lerp(smoothSignal, ridgeSignal, ridgeBlend);
        const float2 blendedGradient = lerp(smoothGradient, ridgeGradient, ridgeBlend);

        const float slopeEnergy = dot(derivativeAccumulator, derivativeAccumulator);
        const float erosionDampFactor = 1.0 / (1.0 + slopeErosionDamping * slopeEnergy);
        const float elevationSupport = (octaveIndex == 0u) ? 1.0 : lerp(0.38, 1.0, saturate(elevationSum * 1.55));
        const float octaveWeight = amplitude * erosionDampFactor * elevationSupport;

        elevationSum += blendedSignal * octaveWeight;
        normalizationSum += amplitude;
        if (octaveIndex < 2u) {
            derivativeAccumulator += blendedGradient * (amplitude * 0.65);
        }

        octavePoint = float2(octavePoint.x * cosineRotate - octavePoint.y * sineRotate,
                             octavePoint.x * sineRotate + octavePoint.y * cosineRotate) *
                      lacunarity;
        amplitude *= gain;
    }

    return float3(saturate(elevationSum / max(normalizationSum, 1.0e-5)), derivativeAccumulator);
}

// Non-periodic, strictly monotonic concave downslope chute incision in [0, 1] via 7-tap downslope Line Integral
// Convolution (Cabral & Leedom 1993) over isotropic C2 2D Simplex noise. Zero periodic cosines (no hatching or
// cross-hatching), zero non-monotonic zero-crossing rings (no pockmarks/dimples), and purely downward concave carving.
float evaluateFlowAlignedConcaveChute2D(float2 domainMeters, float2 localGradientEastSouth, float acrossScaleMeters,
                                        float downslopeStretchRatio, float chuteSharpness, uint seedSalt) {
    const float slopeMagnitudeSquared = dot(localGradientEastSouth, localGradientEastSouth);
    if (slopeMagnitudeSquared < 1.0e-6) {
        return 0.0;
    }
    const float2 downslopeUnit = -localGradientEastSouth * rsqrt(slopeMagnitudeSquared);
    const float safeScaleMeters = max(acrossScaleMeters, 80.0);
    const float inverseScale = 1.0 / safeScaleMeters;
    const float tapStepMeters = safeScaleMeters * clamp(downslopeStretchRatio, 0.5, 2.2) * 0.14;

    static const float tapOffsets[7] = {-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0};
    static const float tapWeights[7] = {0.06, 0.13, 0.20, 0.22, 0.20, 0.13, 0.06};

    float flowAveragedSignal = 0.0;
    [unroll]
    for (uint tapIndex = 0u; tapIndex < 7u; ++tapIndex) {
        const float2 sampleDomain = domainMeters + downslopeUnit * (tapOffsets[tapIndex] * tapStepMeters);
        flowAveragedSignal +=
            evaluateSimplexNoiseWithGradient2D(sampleDomain * inverseScale, seedSalt).x * tapWeights[tapIndex];
    }

    // Strictly monotonic transfer: high flow values stay at 0.0 (broad intact interfluve ribs) while low flow values
    // carve wide open concave swales/chutes without closed zero-crossing trenches or pockmarks.
    const float normalizedFlow = clamp(flowAveragedSignal * 1.42, -1.0, 1.0);
    const float monotonicHollow = saturate(0.5 - 0.5 * normalizedFlow);
    const float smoothHollow = monotonicHollow * monotonicHollow * (3.0 - 2.0 * monotonicHollow);
    const float depthVariation =
        evaluateSimplexNoiseWithGradient2D(domainMeters * (inverseScale * 0.45) + float2(3.7, -2.9),
                                           seedSalt ^ 0x5A3C91E7u)
                .x *
            0.5 +
        0.5;
    return evaluateSafeLandformNonNegativePower(smoothHollow, max(chuteSharpness, 1.0)) *
           lerp(0.45, 1.0, depthVariation);
}
