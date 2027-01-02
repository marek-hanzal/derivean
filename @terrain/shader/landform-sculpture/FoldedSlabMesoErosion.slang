// Slope-modulated derivative-weighted Meso multifractal (50 m .. 800 m) and non-periodic vertical joint-wall
// articulation helpers for the 10x10 km multi-regime landform sculpture library.
// Builds on de Carpentier & Bidarra (2009) Swiss/Jordan gradient-damped turbulence over isotropic C2 2D Simplex
// noise (Perlin 2001; Gustavson 2012). Strictly physical-geometric mechanisms — zero named geological entities.
#pragma once

#include "landform-sculpture/FoldedSlabNoiseCommon.slang"

// Zero-mean slope-gated derivative-weighted Meso multifractal (50 m .. 800 m wavelengths):
// Flat summits, flat tabular plateaus, walkable upland ridge crowns, and valley bottoms stay completely calm
// (zero pimples or goosebumps) while mid-to-steep slopes gain crisp rocky ribs and natural drainage nucleation.
float evaluateSlopeModulatedMesoTurbulenceMeters(float2 domainMeters, float2 macroGradientEastSouth,
                                                 float initialWavelengthMeters, uint octaveCount,
                                                 float ridgeSharpness, float derivativeWarpStrength,
                                                 float slopeDamping, float slopeGateLow, float slopeGateHigh,
                                                 float amplitudeMeters, uint seedSalt) {
    const float macroSlopeMagnitude = length(macroGradientEastSouth);
    const float slopeGate = smoothstep(slopeGateLow, slopeGateHigh, macroSlopeMagnitude);
    if (slopeGate <= 1.0e-4 || amplitudeMeters <= 1.0e-4) {
        return 0.0;
    }

    const float2 downslopeUnit =
        macroSlopeMagnitude > 1.0e-5 ? (-macroGradientEastSouth / macroSlopeMagnitude) : float2(1.0, 0.0);
    const float safeWavelengthMeters = max(initialWavelengthMeters, 90.0);
    float2 octavePoint = domainMeters * (1.0 / safeWavelengthMeters);

    float valueSum = 0.0;
    float weightSum = 0.0;
    float amplitude = 0.55;
    float2 derivativeAccumulator = downslopeUnit * 0.28;

    static const float cosineRotate = 0.80;
    static const float sineRotate = 0.60;
    const float safeBevel = lerp(0.30, 0.14, saturate(ridgeSharpness));

    [loop]
    for (uint octaveIndex = 0u; octaveIndex < octaveCount; ++octaveIndex) {
        const float2 boundedWarp =
            derivativeAccumulator * rsqrt(1.0 + dot(derivativeAccumulator, derivativeAccumulator));
        const float2 warpedPoint = octavePoint + boundedWarp * derivativeWarpStrength;
        const float3 simplexSample =
            evaluateSimplexNoiseWithGradient2D(warpedPoint, seedSalt + octaveIndex * 2246822519u);

        const float signedValue = simplexSample.x;
        const float2 rawGradient = simplexSample.yz;
        const float hyperbolicRoot = sqrt(signedValue * signedValue + safeBevel * safeBevel);
        const float ridgedUnit = saturate(1.0 - (hyperbolicRoot - safeBevel));
        const float2 ridgedGradient = -(signedValue / hyperbolicRoot) * rawGradient;

        const float smoothUnit = signedValue * 0.5 + 0.5;
        const float blendedUnit = lerp(smoothUnit, ridgedUnit, saturate(ridgeSharpness));
        const float2 blendedGradient = lerp(rawGradient * 0.5, ridgedGradient, saturate(ridgeSharpness));

        // Jordan/Swiss slope-energy attenuation damps noisy depressions while sharpening protruding rock ribs.
        const float derivativeEnergy = dot(derivativeAccumulator, derivativeAccumulator);
        const float erosionWeight = 1.0 / (1.0 + slopeDamping * derivativeEnergy);
        const float octaveContributionWeight = amplitude * erosionWeight;

        valueSum += (blendedUnit - 0.52) * octaveContributionWeight;
        weightSum += amplitude;
        derivativeAccumulator += blendedGradient * (amplitude * 0.72);

        octavePoint = float2(octavePoint.x * cosineRotate - octavePoint.y * sineRotate,
                             octavePoint.x * sineRotate + octavePoint.y * cosineRotate) *
                      1.96;
        amplitude *= 0.48;
    }

    const float normalizedSignal = clamp((valueSum / max(weightSum, 1.0e-5)) * 2.15, -1.0, 1.0);
    return normalizedSignal * amplitudeMeters * slopeGate;
}

// Clustered irregular conjugate rock-fracture & drainage-alcove articulation for steep stratified escarpment walls:
// breaks uniform smooth cylinder/curtain regularity into uneven angular rock bastions, wide unbroken slab faces
// alternating with clustered recessed drainage chimneys, and non-uniform bedding recesses (zero accordion ripples!).
float evaluateSteepWallJointArticulationMeters(float2 domainMeters, float elevationMeters,
                                               float2 macroGradientEastSouth, float wallGate, uint seedSalt) {
    if (wallGate <= 1.0e-4) {
        return 0.0;
    }
    const float slopeMagnitudeSquared = dot(macroGradientEastSouth, macroGradientEastSouth);
    if (slopeMagnitudeSquared < 1.0e-5) {
        return 0.0;
    }

    // World-locked oblique conjugate fracture sets (zero contour-periodic accordion pleats!).
    const float2 fractureWarp = float2(
        evaluateSimplexNoiseWithGradient2D(domainMeters * 0.0014 + float2(1.7, -2.3), seedSalt ^ 0x2941u).x,
        evaluateSimplexNoiseWithGradient2D(domainMeters * 0.0014 + float2(-3.1, 1.9), seedSalt ^ 0x5183u).x) * 95.0;
    const float2 warpedMeters = domainMeters + fractureWarp;

    const float2 jointAxisA = float2(warpedMeters.x * 0.86 + warpedMeters.y * 0.51,
                                     -warpedMeters.x * 0.51 + warpedMeters.y * 0.86);
    const float2 jointAxisB = float2(warpedMeters.x * 0.31 - warpedMeters.y * 0.95,
                                     warpedMeters.x * 0.95 + warpedMeters.y * 0.31);

    // Spatial clustering envelope leaves broad raw planar slab faces beside deeply riven fracture gullies.
    const float clusterWeight = smoothstep(
        0.26, 0.76,
        evaluateSimplexFractalNoise2D(domainMeters * 0.0011 + float2(-2.4, 3.8), 2u, seedSalt ^ 0x7A19u) * 0.5 + 0.5);

    const float broadCleftA = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisA * float2(0.0022, 0.00085), seedSalt).x, 0.14);
    const float broadCleftB = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0019, 0.00078), seedSalt ^ 0x6B5Du).x, 0.16);
    const float angularFacetBlock =
        evaluateSimplexNoiseWithGradient2D(jointAxisB * float2(0.0028, 0.0013) + float2(-1.9, 2.7), seedSalt ^ 0x8C43u).x;
    const float beddingLedgeStep =
        evaluateSimplexNoiseWithGradient2D(float2(elevationMeters * 0.0082, jointAxisA.x * 0.0012), seedSalt ^ 0x9E37u)
            .x;

    const float clusteredBase = saturate(max(broadCleftA, broadCleftB * 0.92));
    const float clusteredChuteRecess =
        -(clusteredBase * clusteredBase) * 44.0 * lerp(0.15, 1.0, clusterWeight);
    const float rawSlabArticulation = angularFacetBlock * 18.0 + beddingLedgeStep * 9.0;
    return (clusteredChuteRecess + rawSlabArticulation) * saturate(wallGate);
}

// Single-source world-space oblique dipping lithologic strata + conjugate shear corridor signals (Stock & Montgomery
// 1999; Ramsay & Huber 1987). Shared identically by analytical massif sculpture and GPU hydraulic-thermal bedrock
// resistance so streams deflect obliquely around protruding hard rock bands into sinuous Y-branching valleys.
// Returns float3(primaryStratum in [-1,1], secondaryStratum in [-1,1], conjugateShearCorridor in [0,1]).
float3 evaluateObliqueBedrockFabricSignals(float2 domainHorizontalMeters, float elevationMeters,
                                           float shearBevelWidth, float shearPowerExponent) {
    const float2 organicWarpMeters = float2(
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00062 + float2(2.7, -3.4), 40111u).x,
        evaluateSimplexNoiseWithGradient2D(domainHorizontalMeters * 0.00062 + float2(-4.1, 1.9), 40829u).x) * 210.0;
    const float2 warpedMeters = domainHorizontalMeters + organicWarpMeters;

    const float dippingAxisFirst = (warpedMeters.x * 0.83 + warpedMeters.y * 0.56) * 0.00175 - elevationMeters * 0.00125;
    const float strikeAxisFirst = (-warpedMeters.x * 0.56 + warpedMeters.y * 0.83) * 0.00068;
    const float primaryStratum =
        evaluateSimplexNoiseWithGradient2D(float2(dippingAxisFirst, strikeAxisFirst) + float2(3.1, -1.9), 41117u).x;

    const float dippingAxisSecond =
        (-warpedMeters.x * 0.52 + warpedMeters.y * 0.85) * 0.00245 - elevationMeters * 0.00145;
    const float strikeAxisSecond = (warpedMeters.x * 0.85 + warpedMeters.y * 0.52) * 0.00105;
    const float secondaryStratum =
        evaluateSimplexNoiseWithGradient2D(float2(dippingAxisSecond, strikeAxisSecond) + float2(-2.4, 4.7), 43201u).x;

    const float2 shearAxisFirst = float2(warpedMeters.x * 0.42 + warpedMeters.y * 0.91,
                                         -warpedMeters.x * 0.91 + warpedMeters.y * 0.42);
    const float2 shearAxisSecond = float2(warpedMeters.x * 0.74 - warpedMeters.y * 0.67,
                                          warpedMeters.x * 0.67 + warpedMeters.y * 0.74);
    const float shearTraceFirst = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(shearAxisFirst * float2(0.00185, 0.00072) + float2(1.4, -2.8), 45121u).x,
        shearBevelWidth);
    const float shearTraceSecond = 1.0 - evaluateBeveledAbsolute(
        evaluateSimplexNoiseWithGradient2D(shearAxisSecond * float2(0.00168, 0.00066) + float2(-3.2, 2.1), 47303u).x,
        shearBevelWidth);
    const float conjugateShearCorridor = evaluateSafeLandformNonNegativePower(
        saturate(max(shearTraceFirst, shearTraceSecond * 0.92)), shearPowerExponent);
    return float3(primaryStratum, secondaryStratum, conjugateShearCorridor);
}
