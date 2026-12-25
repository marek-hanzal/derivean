// Edge-preserving exposed-bedrock macro-normal crease resolver and rebase-invariant domain-warped multi-scale
// conjugate geological rock fracture planes with Toksvig (2005) unresolved slope variance transfer.
// References: Perlin (2002); Toksvig (2005); Jarzynski & Olano (2020) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"

struct RockCleavageReliefSample {
    float3 cleavageGradientChart;
    float albedoMultiplier;
    float unresolvedCleavageVariance;
};

// Stage B: sharpens geometric rock creases (> ~20 deg) on exposed dry bedrock while leaving sand, snow, soil, water,
// smooth hills, and silhouette-straddling 2x2 quads strictly untouched.
float3 resolveEdgePreservingRockMacroNormal(float3 interpolatedVertexNormalUnit, float3 surfacePositionDerivativeX,
    float3 surfacePositionDerivativeY, float3 viewDirectionUnit, float eyeDistanceMeters,
    float4 surfaceOpticalChannels, float mineralGrainScale, float waterWeight) {
    const float rockCreaseEligibility = smoothstep(0.28, 0.68, saturate(surfaceOpticalChannels.z)) *
                                        smoothstep(0.15, 0.30, saturate(mineralGrainScale)) *
                                        (1.0 - smoothstep(0.08, 0.38, saturate(surfaceOpticalChannels.w))) *
                                        (1.0 - saturate(waterWeight));
    if (rockCreaseEligibility <= 1.0e-3) return interpolatedVertexNormalUnit;

    const float3 rawFaceCross = cross(surfacePositionDerivativeX, surfacePositionDerivativeY);
    const float crossLengthSquared = dot(rawFaceCross, rawFaceCross);
    if (crossLengthSquared <= 1.0e-12) return interpolatedVertexNormalUnit;
    const float inverseCrossLength = rsqrt(crossLengthSquared);
    const float hemisphereSign = dot(rawFaceCross, interpolatedVertexNormalUnit) < 0.0 ? -1.0 : 1.0;
    const float3 geometricFaceNormalUnit = rawFaceCross * (hemisphereSign * inverseCrossLength);

    const float derivativeLengthX = length(surfacePositionDerivativeX);
    const float derivativeLengthY = length(surfacePositionDerivativeY);
    const float orthogonalityCoherence = smoothstep(
        0.15, 0.45, (crossLengthSquared * inverseCrossLength) / max(derivativeLengthX * derivativeLengthY, 1.0e-12));
    const float stretchCoherence = 1.0 - smoothstep(
        4.5, 10.0, max(derivativeLengthX, derivativeLengthY) / max(min(derivativeLengthX, derivativeLengthY), 1.0e-6));
    const float depthJumpRatio = max(abs(dot(surfacePositionDerivativeX, viewDirectionUnit)),
                                     abs(dot(surfacePositionDerivativeY, viewDirectionUnit))) /
                                 max(eyeDistanceMeters, 1.0);
    const float silhouetteCoherence = smoothstep(
        0.06, 0.24,
        min(dot(interpolatedVertexNormalUnit, viewDirectionUnit), dot(geometricFaceNormalUnit, viewDirectionUnit)));
    const float quadCoherence =
        orthogonalityCoherence * stretchCoherence * (1.0 - smoothstep(0.035, 0.12, depthJumpRatio)) * silhouetteCoherence;
    const float creaseWeight = smoothstep(0.06, 0.22, saturate(1.0 - dot(interpolatedVertexNormalUnit, geometricFaceNormalUnit)));
    // Fade geometric face-normal creases before the 64 m LOD boundary so triangle-size steps never outline squares.
    const float lodCreaseFade = (1.0 - smoothstep(26.0, 56.0, eyeDistanceMeters)) *
                                (1.0 - smoothstep(0.08, 0.24, max(derivativeLengthX, derivativeLengthY)));
    const float blendWeight = 0.72 * rockCreaseEligibility * creaseWeight * quadCoherence * lodCreaseFade;
    return blendWeight > 1.0e-4
        ? normalize(lerp(interpolatedVertexNormalUnit, geometricFaceNormalUnit, blendWeight))
        : interpolatedVertexNormalUnit;
}

// Smooth sedimentary bedding emphasis factor (zero coordinate branching, C1 continuous across quantized attributes).
float evaluateBeddedRockFabricWeight(float clampedGrainScale, float surfaceRoughness) {
    return smoothstep(0.16, 0.30, clampedGrainScale) * (1.0 - smoothstep(0.42, 0.60, clampedGrainScale)) *
           smoothstep(0.68, 0.86, saturate(surfaceRoughness));
}

// Exact dyadic rational projection onto a geological fracture plane family: bit-identical across uint32 chart rebases.
void projectRebaseInvariantFracturePlanePhase(uint3 biasedVoxelCell, float3 voxelFraction, int3 frequencyNumerator,
    uint shiftBits, float phaseWarpCycles, uint planeSalt, out uint cycleIndex, out float cycleFraction) {
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseScale = 1.0 / float(1u << shiftBits);
    const uint3 quotient = biasedVoxelCell >> shiftBits;
    const uint3 remainder = biasedVoxelCell & remainderMask;
    const uint wholeCycles = asuint(frequencyNumerator.x) * quotient.x + asuint(frequencyNumerator.y) * quotient.y +
                             asuint(frequencyNumerator.z) * quotient.z;
    const int remainderDot = frequencyNumerator.x * int(remainder.x) + frequencyNumerator.y * int(remainder.y) +
                             frequencyNumerator.z * int(remainder.z);
    const float localPhaseCycles =
        (float(remainderDot) + dot(float3(frequencyNumerator), voxelFraction)) * inverseScale + phaseWarpCycles;
    const float phaseFloor = floor(localPhaseCycles);
    cycleIndex = wholeCycles + asuint(int(phaseFloor)) + planeSalt;
    cycleFraction = localPhaseCycles - phaseFloor;
}

// Evaluates a C1-continuous zero-mean band-limited chiseled dihedral facet wave (58% broad cleaved face + 34% opposing
// counter-facet separated by crisp beveled corners) and accumulates normal tilt, subtle trough shading, and Toksvig variance.
void accumulateConjugateFracturePlane(uint3 biasedVoxelCell, float3 voxelFraction, int3 frequencyNumerator,
    uint shiftBits, float phaseWarpCycles, float effectiveFootprintMeters, float effectiveVerticalFootprintMeters,
    float planeWeight, float planeAmplitude, float patchModulation, float creviceStrength, uint planeSalt,
    inout float3 rawCleavageGradientInOut, inout float totalCreviceMaskInOut, inout float slabAlbedoOffsetInOut,
    inout float unresolvedVarianceInOut) {
    const float3 frequencyVector = float3(frequencyNumerator);
    const float frequencyMagnitude = length(frequencyVector);
    const float3 planeNormalUnit = frequencyVector / max(frequencyMagnitude, 1.0e-5);
    const float wavelengthMeters = (0.25 * float(1u << shiftBits)) / max(frequencyMagnitude, 1.0e-5);
    const float footprintInCycles =
        max(effectiveFootprintMeters, effectiveVerticalFootprintMeters * abs(planeNormalUnit.y)) /
        max(wavelengthMeters, 1.0e-4);
    const float activeWeight = planeWeight * (1.0 - smoothstep(0.16, 0.46, footprintInCycles));
    const float rootMeanSquareSlope = 0.52 * min(planeAmplitude, 0.28);
    unresolvedVarianceInOut += rootMeanSquareSlope * rootMeanSquareSlope * max(1.0 - activeWeight * activeWeight, 0.0);
    if (activeWeight <= 1.0e-3 || planeAmplitude <= 1.0e-4) return;

    uint cycleIndex;
    float cycleFraction;
    projectRebaseInvariantFracturePlanePhase(biasedVoxelCell, voxelFraction, frequencyNumerator, shiftBits,
                                             phaseWarpCycles, planeSalt, cycleIndex, cycleFraction);

    const float previousSlabWeight = 0.48 + 0.52 * surfaceGrainHash(uint3(cycleIndex - 1u, planeSalt, 607u));
    const float currentSlabWeight = 0.48 + 0.52 * surfaceGrainHash(uint3(cycleIndex, planeSalt, 607u));
    const float counterFaceSpan = 0.42;
    const float cornerBevelWidth = clamp(max(0.08, 0.90 * footprintInCycles), 0.08, 0.20);
    const float slabParameter = saturate(cycleFraction / counterFaceSpan);
    const float continuousSlabWeight =
        lerp(previousSlabWeight, currentSlabWeight, slabParameter * slabParameter * (3.0 - 2.0 * slabParameter));

    // Exact zero-mean broad dihedral rock facets: integral of counterFaceWeight over [0, 1] equals (counterFaceSpan - cornerBevelWidth).
    const float counterFaceWeight = smoothstep(0.0, cornerBevelWidth, cycleFraction) *
                                    (1.0 - smoothstep(counterFaceSpan - cornerBevelWidth, counterFaceSpan, cycleFraction));
    const float primaryFaceSlope = 0.80;
    const float signedFacetSlope =
        (primaryFaceSlope - (primaryFaceSlope / max(counterFaceSpan - cornerBevelWidth, 0.16)) * counterFaceWeight) *
        continuousSlabWeight * patchModulation;

    rawCleavageGradientInOut += planeNormalUnit * (signedFacetSlope * planeAmplitude * activeWeight);
    const float dihedralTroughWeight =
        smoothstep(0.0, cornerBevelWidth, cycleFraction) * (1.0 - smoothstep(0.0, 2.0 * cornerBevelWidth, cycleFraction));
    totalCreviceMaskInOut += dihedralTroughWeight * continuousSlabWeight * patchModulation * creviceStrength *
                             activeWeight * min(1.0, 0.08 / cornerBevelWidth);
    slabAlbedoOffsetInOut += (continuousSlabWeight - 0.74) * patchModulation * activeWeight;
}

RockCleavageReliefSample evaluateExposedBedrockCleavageRelief(uint3 biasedVoxelCell, float3 voxelFraction,
    float3 surfaceNormalUnit, float3 radialUpUnit, float effectiveFootprintMeters,
    float effectiveVerticalFootprintMeters, float eyeDistanceMeters, float4 surfaceOpticalChannels,
    float clampedGrainScale, float slopeSteepness, float coarseNoiseValue, float3 coarseNoiseGradient,
    float3 mediumNoiseGradient, float3 macroNoiseGradient) {
    RockCleavageReliefSample result = {float3(0.0, 0.0, 0.0), 1.0, 0.0};
    const float slopeComplement = 1.0 - saturate(dot(surfaceNormalUnit, radialUpUnit));
    const float rockCleavageGate =
        max(smoothstep(0.28, 0.68, saturate(surfaceOpticalChannels.z)), smoothstep(0.24, 0.58, slopeComplement)) *
        smoothstep(0.15, 0.30, clampedGrainScale) * (1.0 - smoothstep(0.08, 0.38, saturate(surfaceOpticalChannels.w))) *
        (1.0 - 0.65 * saturate(surfaceOpticalChannels.y));
    if (rockCleavageGate <= 1.0e-3) return result;

    // Smooth fabric weights (zero piecewise coordinate branches, zero altitude or attribute seams).
    const float columnarFabricWeight = smoothstep(0.42, 0.62, clampedGrainScale) * (1.0 - smoothstep(0.74, 0.92, clampedGrainScale));
    const float beddedFabricWeight = evaluateBeddedRockFabricWeight(clampedGrainScale, surfaceOpticalChannels.x);

    // Keep <= 25 deg rounded mountain shoulders gentle (~0.18x) and ramp smoothly to crisp facets (1.0x) on >= 38 deg cliffs.
    const float cliffEmphasis = lerp(0.18, 1.0, smoothstep(0.094, 0.215, slopeComplement));
    const float steepCliffCreviceGate = smoothstep(0.38, 0.75, slopeSteepness);
    const float primaryWeight =
        (1.0 - smoothstep(0.28, 0.95, effectiveFootprintMeters)) * (1.0 - smoothstep(160.0, 320.0, eyeDistanceMeters));
    const float secondaryWeight =
        (1.0 - smoothstep(0.036, 0.095, effectiveFootprintMeters)) * (1.0 - smoothstep(18.0, 42.0, eyeDistanceMeters));
    const float macroOutcropWeight = lerp(0.25, 1.0, 1.0 - primaryWeight) *
        (1.0 - smoothstep(0.90, 2.80, effectiveFootprintMeters)) * (1.0 - smoothstep(320.0, 560.0, eyeDistanceMeters));

    const float baseStrength = cliffEmphasis * rockCleavageGate;
    const float primaryCreviceStrength = 0.055 * steepCliffCreviceGate * baseStrength;
    const float secondaryCreviceStrength = 0.025 * steepCliffCreviceGate * baseStrength;

    // Decorrelated organic patch envelopes so fracture slabs taper organically across rock faces instead of marching uniformly.
    const float patchModulationPrimaryA = 0.35 + 0.65 * smoothstep(-0.55, 0.55, coarseNoiseValue + 0.35 * macroNoiseGradient.x);
    const float patchModulationPrimaryB =
        0.35 + 0.65 * smoothstep(-0.55, 0.55, -0.55 * coarseNoiseValue + 0.55 * coarseNoiseGradient.z + 0.35 * macroNoiseGradient.z);
    const float patchModulationColumnar =
        0.35 + 0.65 * smoothstep(-0.55, 0.55, 0.55 * coarseNoiseGradient.x - 0.40 * coarseNoiseGradient.z + 0.35 * macroNoiseGradient.y);

    // Monotonicity-preserving Perlin domain warps (|grad warp| <= 0.35 |k|): undulating fracture lines with ZERO closed caustic loops.
    const float phaseWarpPrimaryA = 0.32 * coarseNoiseValue + 0.14 * dot(coarseNoiseGradient, float3(0.74, -0.38, 0.55)) +
                                    0.028 * dot(mediumNoiseGradient, float3(-0.52, 0.64, 0.56)) + 0.42 * macroNoiseGradient.y;
    const float phaseWarpPrimaryB = -0.28 * coarseNoiseValue + 0.13 * dot(coarseNoiseGradient, float3(-0.48, 0.68, 0.55)) +
                                    0.026 * dot(mediumNoiseGradient, float3(0.68, 0.32, -0.66)) - 0.38 * macroNoiseGradient.x;
    const float phaseWarpColumnarA = 0.24 * coarseNoiseValue + 0.12 * dot(coarseNoiseGradient, float3(0.32, 0.78, -0.54)) +
                                     0.024 * dot(mediumNoiseGradient, float3(-0.62, -0.45, 0.64)) + 0.32 * macroNoiseGradient.z;
    const float phaseWarpColumnarB = -0.24 * coarseNoiseValue + 0.12 * dot(coarseNoiseGradient, float3(-0.70, 0.42, 0.58)) +
                                     0.024 * dot(mediumNoiseGradient, float3(0.48, -0.72, -0.50)) - 0.32 * macroNoiseGradient.y;

    float3 rawCleavageGradient = float3(0.0, 0.0, 0.0);
    float totalCreviceMask = 0.0;
    float slabAlbedoOffset = 0.0;

    // Plane Set A (~38.9 deg dip, ~2.49 m) and Cross-Conjugate Set B (~-54.0 deg dip, ~74 deg azimuth offset, ~3.14 m).
    accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(7, 10, 4), 7u, phaseWarpPrimaryA,
        effectiveFootprintMeters, effectiveVerticalFootprintMeters, primaryWeight, 0.32 * baseStrength,
        patchModulationPrimaryA, primaryCreviceStrength, 271u, rawCleavageGradient, totalCreviceMask,
        slabAlbedoOffset, result.unresolvedCleavageVariance);
    accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(-2, -6, 8), 7u, phaseWarpPrimaryB,
        effectiveFootprintMeters, effectiveVerticalFootprintMeters, primaryWeight, 0.30 * baseStrength,
        patchModulationPrimaryB, primaryCreviceStrength, 523u, rawCleavageGradient, totalCreviceMask,
        slabAlbedoOffset, result.unresolvedCleavageVariance);

    // Steep Joint Set C (~83 deg dip, ~1.94 m & ~2.03 m orthogonal prismatic joints boosted smoothly on columnar basalt).
    accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(-10, 2, 13), 7u, phaseWarpColumnarA,
        effectiveFootprintMeters, effectiveVerticalFootprintMeters, primaryWeight,
        lerp(0.12, 0.32, columnarFabricWeight) * baseStrength, patchModulationColumnar, primaryCreviceStrength, 829u,
        rawCleavageGradient, totalCreviceMask, slabAlbedoOffset, result.unresolvedCleavageVariance);
    if (columnarFabricWeight > 1.0e-3) {
        accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(12, -2, 10), 7u, phaseWarpColumnarB,
            effectiveFootprintMeters, effectiveVerticalFootprintMeters, primaryWeight,
            0.26 * columnarFabricWeight * baseStrength, patchModulationPrimaryA, primaryCreviceStrength, 991u,
            rawCleavageGradient, totalCreviceMask, slabAlbedoOffset, result.unresolvedCleavageVariance);
    }

    // Secondary close-up conjugate fracture chips (~0.67 m and ~0.88 m), strictly gated to near pixels.
    const float secondaryAmplitudeA = 0.14 * baseStrength;
    const float secondaryAmplitudeB = 0.13 * baseStrength;
    if (eyeDistanceMeters < 42.0 && effectiveFootprintMeters < 0.095 && secondaryWeight > 1.0e-3) {
        const float phaseWarpSecondaryA = 0.18 * dot(coarseNoiseGradient, float3(0.42, 0.72, -0.55)) +
                                          0.075 * dot(mediumNoiseGradient, float3(0.75, -0.44, 0.49));
        const float phaseWarpSecondaryB = 0.18 * dot(coarseNoiseGradient, float3(-0.68, -0.35, 0.64)) +
                                          0.075 * dot(mediumNoiseGradient, float3(-0.38, 0.78, 0.50));
        accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(6, 9, 5), 5u, phaseWarpSecondaryA,
            effectiveFootprintMeters, effectiveVerticalFootprintMeters, secondaryWeight, secondaryAmplitudeA,
            patchModulationPrimaryB, secondaryCreviceStrength, 1217u, rawCleavageGradient, totalCreviceMask,
            slabAlbedoOffset, result.unresolvedCleavageVariance);
        accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, int3(-3, -5, 7), 5u, phaseWarpSecondaryB,
            effectiveFootprintMeters, effectiveVerticalFootprintMeters, secondaryWeight, secondaryAmplitudeB,
            patchModulationPrimaryA, secondaryCreviceStrength, 1483u, rawCleavageGradient, totalCreviceMask,
            slabAlbedoOffset, result.unresolvedCleavageVariance);
    } else {
        const float unresolvedSecondarySlopeA = 0.52 * secondaryAmplitudeA;
        const float unresolvedSecondarySlopeB = 0.52 * secondaryAmplitudeB;
        result.unresolvedCleavageVariance += unresolvedSecondarySlopeA * unresolvedSecondarySlopeA + unresolvedSecondarySlopeB * unresolvedSecondarySlopeB;
    }

    // Seamless macro outcrop continuation (~160..560 m) with exact Toksvig variance handoff beyond 560 m.
    const float macroOutcropAmplitude = 0.17 * baseStrength;
    result.unresolvedCleavageVariance += macroOutcropAmplitude * macroOutcropAmplitude * max(1.0 - macroOutcropWeight * macroOutcropWeight, 0.0);
    if (macroOutcropWeight > 1.0e-3) {
        const float3 rawOutcropGradient = coarseNoiseGradient + 0.45 * macroNoiseGradient;
        const float outcropVerticalScale = lerp(lerp(1.0, 0.35, columnarFabricWeight), 1.30, beddedFabricWeight);
        rawCleavageGradient += rawOutcropGradient * (1.0 / (0.35 + length(rawOutcropGradient))) *
                               float3(1.0, outcropVerticalScale, 1.0) * (macroOutcropAmplitude * macroOutcropWeight);
        result.albedoMultiplier *= 1.0 + 0.045 * coarseNoiseValue * baseStrength * macroOutcropWeight;
    }

    // Project onto surface tangent plane before smooth <= 0.28 slope cap so terminator facets stay crisp with zero black holes.
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = normalize(cross(eastTangentUnit, radialUpUnit));
    const float3 surfaceNormalChart =
        float3(dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit), dot(surfaceNormalUnit, southTangentUnit));
    const float3 rawTangentGradient = rawCleavageGradient - surfaceNormalChart * dot(rawCleavageGradient, surfaceNormalChart);
    const float maximumCleavageSlope = 0.28;
    const float rawTangentLength = length(rawTangentGradient);
    if (rawTangentLength > 1.0e-5) {
        result.cleavageGradientChart = rawTangentGradient *
            (maximumCleavageSlope * rsqrt(maximumCleavageSlope * maximumCleavageSlope + rawTangentLength * rawTangentLength));
    }
    const float slabToneMultiplier = 1.0 + clamp(slabAlbedoOffset * 0.040 * baseStrength, -0.040, 0.040);
    result.albedoMultiplier *= (1.0 - min(totalCreviceMask, 0.075)) * slabToneMultiplier;
    return result;
}
