// Strike-rotated rebase-invariant domain-warped conjugate rock fracture planes, edge-preserving rock crease macro
// normals, and 3 steep-rock micro-fabrics (columnar basalt, orthogonal jointed sedimentary bedding, and dipping alpine
// metamorphic foliation) with Toksvig (2005) slope variance transfer (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceRockFabrics.slang"

struct RockCleavageReliefSample {
    float3 cleavageGradientChart;
    float albedoMultiplier, unresolvedCleavageVariance;
};
struct RockCleavageAccumulation {
    float3 gradientChart;
    float creviceMask, slabAlbedoOffset, unresolvedVariance;
};

float3 resolveEdgePreservingRockMacroNormal(float3 interpolatedVertexNormalUnit) { return interpolatedVertexNormalUnit; }

// Sharpens steep exposed bedrock creases where the geometric triangle face normal diverges sharply from the smooth
// vertex normal (dot < 0.94), blending up to 45 percent toward the angular facet normal and fading beyond 60 m.
// Strictly uniform control flow: screen-space derivatives execute unconditionally before any conditional return.
float3 resolveEdgePreservingRockMacroNormal(
    float3 interpolatedVertexNormalUnit, float3 surfaceOffsetFromEyeMeters, float exposedBedrockStrata,
    bool layeredSurfaceEnabled
) {
    const float3 positionDerivativeX = ddx(surfaceOffsetFromEyeMeters);
    const float3 positionDerivativeY = ddy(surfaceOffsetFromEyeMeters);
    const float3 rawFaceNormal = cross(positionDerivativeX, positionDerivativeY);
    const float faceLengthSquared = dot(rawFaceNormal, rawFaceNormal);
    const float rockExposureGate = smoothstep(0.28, 0.65, saturate(exposedBedrockStrata));
    const float distanceFade = 1.0 - smoothstep(45.0, 75.0, length(surfaceOffsetFromEyeMeters));
    if (faceLengthSquared <= 1.0e-12 || rockExposureGate <= 1.0e-3 || distanceFade <= 1.0e-3) {
        return interpolatedVertexNormalUnit;
    }
    float3 geometricFaceNormalUnit = rawFaceNormal * rsqrt(faceLengthSquared);
    if (dot(geometricFaceNormalUnit, interpolatedVertexNormalUnit) < 0.0) geometricFaceNormalUnit = -geometricFaceNormalUnit;
    const float creaseDivergenceWeight = smoothstep(0.94, 0.72, dot(geometricFaceNormalUnit, interpolatedVertexNormalUnit));
    const float blendStrength = (layeredSurfaceEnabled ? 0.45 : 0.42) * rockExposureGate * creaseDivergenceWeight * distanceFade;
    return blendStrength > 1.0e-4 ? normalize(lerp(interpolatedVertexNormalUnit, geometricFaceNormalUnit, blendStrength))
                                  : interpolatedVertexNormalUnit;
}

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

// Evaluates a C1-continuous zero-mean band-limited chiseled dihedral facet wave and accumulates normal tilt + variance.
void accumulateConjugateFracturePlane(uint3 biasedVoxelCell, float3 voxelFraction, int3 frequencyNumerator,
    uint shiftBits, float phaseWarpCycles, float effectiveFootprintMeters, float effectiveVerticalFootprintMeters,
    float planeWeight, float planeAmplitude, float patchModulation, float creviceStrength, uint planeSalt,
    inout RockCleavageAccumulation accumulationInOut) {
    const float3 frequencyVector = float3(frequencyNumerator);
    const float frequencyMagnitude = length(frequencyVector);
    const float3 planeNormalUnit = frequencyVector / max(frequencyMagnitude, 1.0e-5);
    const float wavelengthMeters = (0.25 * float(1u << shiftBits)) / max(frequencyMagnitude, 1.0e-5);
    const float footprintInCycles =
        max(effectiveFootprintMeters, effectiveVerticalFootprintMeters * abs(planeNormalUnit.y)) / max(wavelengthMeters, 1.0e-4);
    const float activeWeight = planeWeight * (1.0 - smoothstep(0.16, 0.46, footprintInCycles));
    const float rootMeanSquareSlope = 0.52 * min(planeAmplitude, 0.56);
    accumulationInOut.unresolvedVariance += rootMeanSquareSlope * rootMeanSquareSlope * max(1.0 - activeWeight * activeWeight, 0.0);
    if (activeWeight <= 1.0e-3 || planeAmplitude <= 1.0e-4) return;

    uint cycleIndex;
    float cycleFraction;
    projectRebaseInvariantFracturePlanePhase(biasedVoxelCell, voxelFraction, frequencyNumerator, shiftBits,
                                             phaseWarpCycles, planeSalt, cycleIndex, cycleFraction);
    const float previousSlabWeight = 0.48 + 0.52 * surfaceGrainHash(uint3(cycleIndex - 1u, planeSalt, 607u));
    const float currentSlabWeight = 0.48 + 0.52 * surfaceGrainHash(uint3(cycleIndex, planeSalt, 607u));
    const float counterFaceSpan = 0.46;
    const float cornerBevelWidth = clamp(max(0.12, 0.90 * footprintInCycles), 0.12, 0.22);
    const float slabParameter = saturate(cycleFraction / counterFaceSpan);
    const float continuousSlabWeight =
        lerp(previousSlabWeight, currentSlabWeight, slabParameter * slabParameter * (3.0 - 2.0 * slabParameter));
    const float counterFaceWeight = smoothstep(0.0, cornerBevelWidth, cycleFraction) *
                                    (1.0 - smoothstep(counterFaceSpan - cornerBevelWidth, counterFaceSpan, cycleFraction));
    const float signedFacetSlope = (0.62 - (0.62 / max(counterFaceSpan - cornerBevelWidth, 0.16)) * counterFaceWeight) *
                                   continuousSlabWeight * patchModulation;
    accumulationInOut.gradientChart += planeNormalUnit * (signedFacetSlope * planeAmplitude * activeWeight);
    const float dihedralTroughWeight =
        smoothstep(0.0, cornerBevelWidth, cycleFraction) * (1.0 - smoothstep(0.0, 2.0 * cornerBevelWidth, cycleFraction));
    accumulationInOut.creviceMask += dihedralTroughWeight * continuousSlabWeight * patchModulation * creviceStrength *
                                     activeWeight * min(1.0, 0.08 / cornerBevelWidth);
    accumulationInOut.slabAlbedoOffset += (continuousSlabWeight - 0.74) * patchModulation * activeWeight;
}

// Smoothly blends a fracture plane across the two bracketing 22.5-degree dyadic azimuths (C1 continuous across all
// 8 sector boundaries and the 180-degree nematic seam; bit-exact rebase invariant).
void accumulateStrikeBlendedFracturePlane(uint3 biasedVoxelCell, float3 voxelFraction, int3 firstNumerator,
    int3 secondNumerator, StrikeAzimuthSectorBlend azimuth, uint shiftBits, float phaseWarpCycles,
    float effectiveFootprintMeters, float effectiveVerticalFootprintMeters, float planeWeight, float planeAmplitude,
    float patchModulation, float creviceStrength, uint planeSalt, inout RockCleavageAccumulation accumulationInOut) {
    const float firstWeight = 1.0 - azimuth.blendWeight;
    if (firstWeight > 1.0e-3) {
        accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, firstNumerator, shiftBits, phaseWarpCycles,
            effectiveFootprintMeters, effectiveVerticalFootprintMeters, planeWeight, planeAmplitude * firstWeight,
            patchModulation, creviceStrength * firstWeight, planeSalt + azimuth.firstIndex * 37u, accumulationInOut);
    }
    if (azimuth.blendWeight > 1.0e-3) {
        accumulateConjugateFracturePlane(biasedVoxelCell, voxelFraction, secondNumerator, shiftBits, phaseWarpCycles,
            effectiveFootprintMeters, effectiveVerticalFootprintMeters, planeWeight, planeAmplitude * azimuth.blendWeight,
            patchModulation, creviceStrength * azimuth.blendWeight, planeSalt + azimuth.secondIndex * 37u, accumulationInOut);
    }
}

RockCleavageReliefSample evaluateExposedBedrockCleavageRelief(uint3 biasedVoxelCell, float3 voxelFraction,
    float3 surfaceNormalUnit, float3 radialUpUnit, float effectiveFootprintMeters,
    float effectiveVerticalFootprintMeters, float eyeDistanceMeters, float4 surfaceOpticalChannels,
    float clampedGrainScale, float slopeSteepness, float coarseNoiseValue, float3 coarseNoiseGradient,
    float3 mediumNoiseGradient, float3 macroNoiseGradient, UnpackedGeologicalStructure geological,
    bool layeredSurfaceEnabled = false) {
    RockCleavageReliefSample result = {float3(0.0, 0.0, 0.0), 1.0, 0.0};
    const float slopeComplement = 1.0 - saturate(dot(surfaceNormalUnit, radialUpUnit));
    const float exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float rockCleavageGate =
        max(smoothstep(0.28, 0.68, exposedBedrockStrata), smoothstep(0.24, 0.58, slopeComplement)) *
        smoothstep(0.15, 0.30, clampedGrainScale) * (1.0 - smoothstep(0.08, 0.38, saturate(surfaceOpticalChannels.w))) *
        (1.0 - 0.65 * saturate(surfaceOpticalChannels.y));
    if (rockCleavageGate <= 1.0e-3) return result;

    const StrikeAzimuthSectorBlend azimuth = resolveStrikeAzimuthSectorBlend(geological.strikeChartUnit);
    const uint firstIndex = azimuth.firstIndex, secondIndex = azimuth.secondIndex;
    const int2 strikeFirst = dyadicStrikeHorizontalVectors[firstIndex], strikeSecond = dyadicStrikeHorizontalVectors[secondIndex];
    const int2 crossFirst = dyadicStrikeHorizontalVectors[(firstIndex + 3u) & 7u];
    const int2 crossSecond = dyadicStrikeHorizontalVectors[(secondIndex + 3u) & 7u];
    const float columnarFabricWeight = max(geological.columnarBasaltWeight,
        smoothstep(0.42, 0.62, clampedGrainScale) * (1.0 - smoothstep(0.74, 0.92, clampedGrainScale)) * 0.55);
    const float beddedFabricWeight = max(geological.sedimentaryBeddingWeight,
        evaluateBeddedRockFabricWeight(clampedGrainScale, surfaceOpticalChannels.x));
    const float foliationFabricWeight = geological.metamorphicFoliationWeight;

    const float exposedPlateFloor = lerp(0.08, 0.38, smoothstep(0.32, 0.42, exposedBedrockStrata));
    const float cliffEmphasis = lerp(exposedPlateFloor, 1.0, smoothstep(0.12, 0.25, slopeComplement));
    const float steepCliffCreviceGate = max(smoothstep(0.38, 0.75, slopeSteepness), layeredSurfaceEnabled ? 0.35 * exposedBedrockStrata : 0.0);
    const float primaryWeight = (1.0 - smoothstep(0.18, 0.52, effectiveFootprintMeters)) * (1.0 - smoothstep(90.0, 200.0, eyeDistanceMeters));
    const float secondaryWeight = (1.0 - smoothstep(0.036, 0.095, effectiveFootprintMeters)) * (1.0 - smoothstep(18.0, 42.0, eyeDistanceMeters));
    const float macroOutcropWeight = lerp(0.25, 1.0, 1.0 - primaryWeight) * (1.0 - smoothstep(0.90, 2.80, effectiveFootprintMeters)) *
                                     (1.0 - smoothstep(260.0, 520.0, eyeDistanceMeters));

    const float baseStrength = cliffEmphasis * rockCleavageGate;
    const float primaryCreviceStrength = 0.055 * steepCliffCreviceGate * baseStrength;
    const float secondaryCreviceStrength = 0.025 * steepCliffCreviceGate * baseStrength;
    const float patchFirst = 0.35 + 0.65 * smoothstep(-0.55, 0.55, coarseNoiseValue + 0.35 * macroNoiseGradient.x);
    const float patchSecond = 0.35 + 0.65 * smoothstep(-0.55, 0.55, -0.55 * coarseNoiseValue + 0.55 * coarseNoiseGradient.z + 0.35 * macroNoiseGradient.z);
    const float patchThird = 0.35 + 0.65 * smoothstep(-0.55, 0.55, 0.55 * coarseNoiseGradient.x - 0.40 * coarseNoiseGradient.z + 0.35 * macroNoiseGradient.y);
    const float warpFirst = 0.85 * coarseNoiseValue + 0.34 * dot(coarseNoiseGradient, float3(0.74, -0.38, 0.55)) +
                            0.055 * dot(mediumNoiseGradient, float3(-0.52, 0.64, 0.56)) + 1.15 * macroNoiseGradient.y;
    const float warpSecond = -0.78 * coarseNoiseValue + 0.30 * dot(coarseNoiseGradient, float3(-0.48, 0.68, 0.55)) +
                             0.050 * dot(mediumNoiseGradient, float3(0.68, 0.32, -0.66)) - 1.08 * macroNoiseGradient.x;
    const float warpColumn = 0.26 * coarseNoiseValue + 0.12 * dot(coarseNoiseGradient, float3(0.32, 0.78, -0.54)) +
                             0.024 * dot(mediumNoiseGradient, float3(-0.62, -0.45, 0.64)) + 0.34 * macroNoiseGradient.z;
    RockCleavageAccumulation accumulation = {float3(0.0, 0.0, 0.0), 0.0, 0.0, 0.0};

    // In layered mode, the 512x512 baked lithology arrays supply realistic rock cleavage/joints directly without
    // double-stacking synthetic periodic 4-6 m egg-carton normal waves across grazing-lit ridges.
    if (!layeredSurfaceEnabled) {
        const float strikeAnisotropy = lerp(0.80, 1.15, geological.strikeCoherence);
        accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(-strikeFirst.y, 8, strikeFirst.x),
            int3(-strikeSecond.y, 8, strikeSecond.x), azimuth, 7u, warpFirst, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
            primaryWeight, lerp(0.34, 0.42, foliationFabricWeight) * strikeAnisotropy * baseStrength, patchFirst, primaryCreviceStrength, 271u, accumulation);
        accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(crossFirst.y, -12, -crossFirst.x),
            int3(crossSecond.y, -12, -crossSecond.x), azimuth, 8u, warpSecond, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
            primaryWeight, lerp(0.32, 0.24, columnarFabricWeight) * lerp(1.12, 0.88, geological.strikeCoherence) * baseStrength,
            patchSecond, primaryCreviceStrength, 523u, accumulation);
        if (columnarFabricWeight > 1.0e-3) {
            const float columnarAmplitude = 0.30 * columnarFabricWeight * baseStrength;
            const int2 axisOneFirst = dyadicColumnarBasaltAxisOne[firstIndex], axisOneSecond = dyadicColumnarBasaltAxisOne[secondIndex];
            const int2 axisTwoFirst = dyadicColumnarBasaltAxisTwo[firstIndex], axisTwoSecond = dyadicColumnarBasaltAxisTwo[secondIndex];
            const int2 axisThreeFirst = dyadicColumnarBasaltAxisThree[firstIndex], axisThreeSecond = dyadicColumnarBasaltAxisThree[secondIndex];
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(axisOneFirst.x, 1, axisOneFirst.y),
                int3(axisOneSecond.x, 1, axisOneSecond.y), azimuth, 7u, warpColumn, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, columnarAmplitude, patchThird, primaryCreviceStrength, 829u, accumulation);
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(axisTwoFirst.x, 1, axisTwoFirst.y),
                int3(axisTwoSecond.x, 1, axisTwoSecond.y), azimuth, 7u, -warpColumn, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, columnarAmplitude, patchFirst, primaryCreviceStrength, 991u, accumulation);
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(axisThreeFirst.x, 1, axisThreeFirst.y),
                int3(axisThreeSecond.x, 1, axisThreeSecond.y), azimuth, 7u, 0.65 * warpFirst, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, columnarAmplitude, patchSecond, primaryCreviceStrength, 1087u, accumulation);
        }
        if (beddedFabricWeight > 1.0e-3) {
            const float jointAmplitude = 0.26 * beddedFabricWeight * baseStrength;
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(strikeFirst.x, 0, strikeFirst.y),
                int3(strikeSecond.x, 0, strikeSecond.y), azimuth, 7u, 0.35 * warpFirst, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, jointAmplitude, patchFirst, primaryCreviceStrength, 1301u, accumulation);
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(-strikeFirst.y, 0, strikeFirst.x),
                int3(-strikeSecond.y, 0, strikeSecond.x), azimuth, 7u, 0.35 * warpSecond, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, jointAmplitude, patchSecond, primaryCreviceStrength, 1427u, accumulation);
        }
        if (foliationFabricWeight > 1.0e-3) {
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(-strikeFirst.y, 6, strikeFirst.x),
                int3(-strikeSecond.y, 6, strikeSecond.x), azimuth, 6u, 0.45 * warpSecond, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                primaryWeight, 0.28 * foliationFabricWeight * strikeAnisotropy * baseStrength, patchThird, primaryCreviceStrength, 1571u, accumulation);
        }
        const float secondaryAmplitude = lerp(0.15, 0.20, foliationFabricWeight) * baseStrength;
        if (eyeDistanceMeters < 42.0 && effectiveFootprintMeters < 0.095 && secondaryWeight > 1.0e-3) {
            const float secondaryWarp = 0.18 * dot(coarseNoiseGradient, float3(0.42, 0.72, -0.55)) + 0.075 * dot(mediumNoiseGradient, float3(0.75, -0.44, 0.49));
            accumulateStrikeBlendedFracturePlane(biasedVoxelCell, voxelFraction, int3(-strikeFirst.y, 8, strikeFirst.x),
                int3(-strikeSecond.y, 8, strikeSecond.x), azimuth, 5u, secondaryWarp, effectiveFootprintMeters, effectiveVerticalFootprintMeters,
                secondaryWeight, secondaryAmplitude, patchSecond, secondaryCreviceStrength, 1217u, accumulation);
        } else {
            const float firstWeight = 1.0 - azimuth.blendWeight, unresolvedSlope = 0.52 * min(secondaryAmplitude, 0.56);
            accumulation.unresolvedVariance += unresolvedSlope * unresolvedSlope * (firstWeight * firstWeight + azimuth.blendWeight * azimuth.blendWeight);
        }
    }

    const float macroOutcropAmplitude = (layeredSurfaceEnabled ? 0.08 : 0.19) * baseStrength;
    accumulation.unresolvedVariance += macroOutcropAmplitude * macroOutcropAmplitude * max(1.0 - macroOutcropWeight * macroOutcropWeight, 0.0);
    if (macroOutcropWeight > 1.0e-3) {
        const float3 rawOutcropGradient = coarseNoiseGradient + 0.45 * macroNoiseGradient;
        const float outcropVerticalScale = lerp(lerp(1.0, 0.35, columnarFabricWeight), 1.30, beddedFabricWeight);
        accumulation.gradientChart += rawOutcropGradient * (1.0 / (0.35 + length(rawOutcropGradient))) *
                                      float3(1.0, outcropVerticalScale, 1.0) * (macroOutcropAmplitude * macroOutcropWeight);
        result.albedoMultiplier *= 1.0 + 0.045 * coarseNoiseValue * baseStrength * macroOutcropWeight;
    }

    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = normalize(cross(eastTangentUnit, radialUpUnit));
    const float3 surfaceNormalChart = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit), dot(surfaceNormalUnit, southTangentUnit));
    const float3 rawTangentGradient = accumulation.gradientChart - surfaceNormalChart * dot(accumulation.gradientChart, surfaceNormalChart);
    const float maximumCleavageSlope = 0.56, rawTangentLength = length(rawTangentGradient);
    if (rawTangentLength > 1.0e-5) {
        result.cleavageGradientChart = rawTangentGradient *
            (maximumCleavageSlope * rsqrt(maximumCleavageSlope * maximumCleavageSlope + rawTangentLength * rawTangentLength));
    }
    const float slabToneMultiplier = 1.0 + clamp(accumulation.slabAlbedoOffset * 0.045 * baseStrength, -0.055, 0.055);
    result.albedoMultiplier *= (1.0 - min(accumulation.creviceMask, layeredSurfaceEnabled ? 0.28 : 0.075)) * slabToneMultiplier;
    result.unresolvedCleavageVariance = accumulation.unresolvedVariance;
    return result;
}
