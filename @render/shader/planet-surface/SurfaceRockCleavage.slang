// Edge-preserving exposed-bedrock macro-normal crease resolver, rebase-invariant 3D/2D Voronoi planar rock cleavage
// facets with Toksvig (2005) variance transfer, and band-limited asymmetric stepped stratigraphic caprock ledges.
// References: van Leer (1974); Worley (1996); Toksvig (2005); Jarzynski & Olano (2020) (docs/credits.md).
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
    const float blendWeight = 0.72 * rockCreaseEligibility * creaseWeight * quadCoherence;
    return blendWeight > 1.0e-4
        ? normalize(lerp(interpolatedVertexNormalUnit, geometricFaceNormalUnit, blendWeight))
        : interpolatedVertexNormalUnit;
}

float3 unpackCleavageCellJitter(uint hashBits) {
    return 0.175 + 0.65 * (float3(float(hashBits & 1023u), float((hashBits >> 10u) & 1023u),
                                  float((hashBits >> 20u) & 1023u)) * (1.0 / 1023.0));
}

float4 unpackSignedCleavageChannels(uint hashBits) {
    return float4(float(hashBits & 255u), float((hashBits >> 8u) & 255u), float((hashBits >> 16u) & 255u),
                  float((hashBits >> 24u) & 255u)) * (2.0 / 255.0) - 1.0;
}

void splitRebaseInvariantCleavageCell(uint3 biasedVoxelCell, float3 voxelFraction, uint numerator, uint shiftBits,
                                      uint3 seedSalt, out uint3 originCell, out float3 localFraction) {
    const uint remainderMask = (1u << shiftBits) - 1u;
    const float inverseScale = 1.0 / float(1u << shiftBits);
    const uint3 scaledRemainder = (biasedVoxelCell & remainderMask) * numerator;
    const float3 cellOffset = float3(scaledRemainder & remainderMask) * inverseScale + voxelFraction * (float(numerator) * inverseScale);
    const float3 offsetFloor = floor(cellOffset);
    originCell = (biasedVoxelCell >> shiftBits) * numerator + (scaledRemainder >> shiftBits) + seedSalt + asuint(int3(offsetFloor));
    localFraction = cellOffset - offsetFloor;
}

void evaluateCleavageBevelAndCrevice(float edgeDistance, float footprintInCells, float minimumBevelWidth,
                                     float minimumCreviceWidth, float creviceReferenceWidth, out float bevelWidth,
                                     out float interiorWeight, out float creviceMask) {
    bevelWidth = max(minimumBevelWidth, 1.40 * footprintInCells);
    interiorWeight = smoothstep(0.0, bevelWidth, edgeDistance);
    const float creviceWidth = max(minimumCreviceWidth, 1.20 * footprintInCells);
    creviceMask = (1.0 - smoothstep(0.0, creviceWidth, edgeDistance)) * min(1.0, creviceReferenceWidth / creviceWidth);
}

// Band-limited asymmetric stepped stratigraphic caprock ledge (steep riser + flat bench) whose sharpness relaxes
// smoothly when vertical pixel footprint approaches wavelength (zero curved-cliff zebra Moire).
float2 evaluateSteppedStratigraphicLedgeOneDimensional(float elevationMeters, float wavelengthMeters,
    float effectiveVerticalFootprintMeters, uint layerSalt) {
    const float scaledElevation = elevationMeters / wavelengthMeters;
    const float layerFloor = floor(scaledElevation);
    const uint baseLayer = asuint(int(layerFloor) + 0x20000000);
    const float lowerValue = surfaceGrainHash(uint3(baseLayer, layerSalt, 193u)) * 2.0 - 1.0;
    const float upperValue = surfaceGrainHash(uint3(baseLayer + 1u, layerSalt, 193u)) * 2.0 - 1.0;
    const float stepGain = clamp(wavelengthMeters / max(4.0 * effectiveVerticalFootprintMeters, wavelengthMeters * 0.12), 1.0, 6.0);
    const float riserParameter = saturate(((scaledElevation - layerFloor) - 0.18 * (1.0 - 1.0 / stepGain)) * stepGain);
    const float fade = riserParameter * riserParameter * riserParameter * (riserParameter * (6.0 * riserParameter - 15.0) + 10.0);
    const float fadeDerivative = 30.0 * riserParameter * riserParameter * (riserParameter - 1.0) * (riserParameter - 1.0);
    const float dampedStepSlope = stepGain / (1.0 + 0.30 * (stepGain - 1.0));
    return float2(lerp(lowerValue, upperValue, fade), (upperValue - lowerValue) * (fadeDerivative * dampedStepSlope) / wavelengthMeters);
}

// Close-up (~0.381 m) 9-tap 2D Worley fracture chips on the dominant face plane, strictly gated to near pixels.
void accumulateCloseUpFractureChipsTwoDimensional(uint3 biasedVoxelCell, float3 voxelFraction,
    float3 surfaceNormalUnit, float effectiveFootprintMeters, float chipWeight, float chipTiltAmplitude,
    float chipCreviceStrength, inout float3 gradientChartInOut, inout float albedoMultiplierInOut) {
    const float3 absoluteNormal = abs(surfaceNormalUnit);
    const float dominantComponent = max(absoluteNormal.x, max(absoluteNormal.y, absoluteNormal.z));
    const float secondComponent =
        absoluteNormal.x + absoluteNormal.y + absoluteNormal.z - dominantComponent - min(absoluteNormal.x, min(absoluteNormal.y, absoluteNormal.z));
    const float activeChipWeight = chipWeight * smoothstep(0.02, 0.14, dominantComponent - secondComponent);
    if (activeChipWeight <= 1.0e-3) return;

    uint3 chipOriginCell;
    float3 chipLocalFraction;
    splitRebaseInvariantCleavageCell(biasedVoxelCell, voxelFraction, 21u, 5u, uint3(881u, 547u, 937u), chipOriginCell, chipLocalFraction);

    const bool topDominant = absoluteNormal.y >= absoluteNormal.x && absoluteNormal.y >= absoluteNormal.z;
    const bool eastDominant = !topDominant && absoluteNormal.x >= absoluteNormal.z;
    const uint axisIdentifier = topDominant ? 0u : (eastDominant ? 1u : 2u);
    const uint2 planeOriginCell = topDominant ? chipOriginCell.xz : (eastDominant ? chipOriginCell.zy : chipOriginCell.xy);
    const float2 planeLocalFraction = topDominant ? chipLocalFraction.xz : (eastDominant ? chipLocalFraction.zy : chipLocalFraction.xy);

    float nearestDistanceSquared = 1.0e9;
    float secondDistanceSquared = 1.0e9;
    float2 nearestVector = float2(0.0, 0.0);
    float2 secondVector = float2(1.0, 0.0);
    uint2 nearestCellIdentifier = planeOriginCell;
    const uint planeSalt = axisIdentifier * 997u + 131u;
    for (int offsetSecondAxis = -1; offsetSecondAxis <= 1; ++offsetSecondAxis) {
        for (int offsetFirstAxis = -1; offsetFirstAxis <= 1; ++offsetFirstAxis) {
            const uint2 neighborCell = planeOriginCell + asuint(int2(offsetFirstAxis, offsetSecondAxis));
            const float2 featureVector = float2(float(offsetFirstAxis), float(offsetSecondAxis)) +
                                         unpackCleavageCellJitter(surfaceGrainHashBits(uint3(neighborCell, planeSalt))).xy - planeLocalFraction;
            const float distanceSquared = dot(featureVector, featureVector);
            if (distanceSquared < nearestDistanceSquared) {
                secondDistanceSquared = nearestDistanceSquared; secondVector = nearestVector;
                nearestDistanceSquared = distanceSquared; nearestVector = featureVector; nearestCellIdentifier = neighborCell;
            } else if (distanceSquared < secondDistanceSquared) {
                secondDistanceSquared = distanceSquared; secondVector = featureVector;
            }
        }
    }

    const float2 bisectorDifference = secondVector - nearestVector;
    const float bisectorLengthSquared = dot(bisectorDifference, bisectorDifference);
    const float2 bisectorNormalUnit = bisectorLengthSquared > 1.0e-8 ? (bisectorDifference * rsqrt(bisectorLengthSquared)) : float2(1.0, 0.0);
    const float edgeDistance = max(dot(0.5 * (secondVector + nearestVector), bisectorNormalUnit), 0.0);
    float chipBevelWidth, chipInteriorWeight, chipCreviceMask;
    evaluateCleavageBevelAndCrevice(edgeDistance, effectiveFootprintMeters * (21.0 / 8.0), 0.06, 0.05, 0.06,
                                    chipBevelWidth, chipInteriorWeight, chipCreviceMask);
    const float4 chipChannels = unpackSignedCleavageChannels(surfaceGrainHashBits(uint3(nearestCellIdentifier, planeSalt ^ 0x517CC1B7u)));
    const float2 combinedPlaneGradient =
        chipChannels.xy * chipInteriorWeight - bisectorNormalUnit * (0.28 * (1.0 - chipInteriorWeight) * min(1.0, 0.09 / chipBevelWidth));
    const float3 chipGradientChart = topDominant
        ? float3(combinedPlaneGradient.x, 0.0, combinedPlaneGradient.y)
        : (eastDominant ? float3(0.0, combinedPlaneGradient.y, combinedPlaneGradient.x) : float3(combinedPlaneGradient.x, combinedPlaneGradient.y, 0.0));
    gradientChartInOut += chipGradientChart * (chipTiltAmplitude * activeChipWeight);
    albedoMultiplierInOut *= (1.0 - chipCreviceStrength * activeChipWeight * chipCreviceMask) *
                             (1.0 + 0.045 * chipChannels.z * chipInteriorWeight * activeChipWeight);
}

RockCleavageReliefSample evaluateExposedBedrockCleavageRelief(uint3 biasedVoxelCell, float3 voxelFraction,
    float3 surfaceNormalUnit, float3 radialUpUnit, float effectiveFootprintMeters,
    float effectiveVerticalFootprintMeters, float eyeDistanceMeters, float4 surfaceOpticalChannels,
    float clampedGrainScale) {
    RockCleavageReliefSample result;
    result.cleavageGradientChart = float3(0.0, 0.0, 0.0);
    result.albedoMultiplier = 1.0;
    result.unresolvedCleavageVariance = 0.0;

    const float wetness = saturate(surfaceOpticalChannels.y);
    const float slopeComplement = 1.0 - saturate(dot(surfaceNormalUnit, radialUpUnit));
    const float rockCleavageGate =
        max(smoothstep(0.28, 0.68, saturate(surfaceOpticalChannels.z)), smoothstep(0.22, 0.58, slopeComplement)) *
        smoothstep(0.15, 0.30, clampedGrainScale) * (1.0 - smoothstep(0.08, 0.38, saturate(surfaceOpticalChannels.w))) *
        (1.0 - 0.65 * wetness);
    if (rockCleavageGate <= 1.0e-3) return result;

    // Data-driven anisotropic rock fabric from optical attributes (zero material-name branches).
    const float columnarFabricWeight =
        smoothstep(0.42, 0.62, clampedGrainScale) * (1.0 - smoothstep(0.74, 0.92, clampedGrainScale));
    const float beddedFabricWeight = smoothstep(0.18, 0.30, clampedGrainScale) *
                                     (1.0 - smoothstep(0.42, 0.58, clampedGrainScale)) *
                                     smoothstep(0.74, 0.84, saturate(surfaceOpticalChannels.x));
    float verticalAxisScale = lerp(1.05, 1.00, smoothstep(0.78, 0.94, clampedGrainScale));
    verticalAxisScale = lerp(lerp(verticalAxisScale, 0.52, columnarFabricWeight), 1.95, beddedFabricWeight);

    const float slopeFactor = smoothstep(0.03, 0.32, slopeComplement);
    const float cliffEmphasis = lerp(0.12, 1.0, slopeFactor);
    const float primaryWeight = (1.0 - smoothstep(0.22, 0.80, effectiveFootprintMeters)) * (1.0 - smoothstep(140.0, 260.0, eyeDistanceMeters));
    const float secondaryWeight = (1.0 - smoothstep(0.032, 0.085, effectiveFootprintMeters)) * (1.0 - smoothstep(18.0, 38.0, eyeDistanceMeters));
    const float primaryTiltAmplitude = 0.36 * cliffEmphasis * rockCleavageGate;
    const float secondaryTiltAmplitude = 0.16 * cliffEmphasis * rockCleavageGate;
    result.unresolvedCleavageVariance =
        primaryTiltAmplitude * primaryTiltAmplitude * max(1.0 - primaryWeight * primaryWeight, 0.0) +
        secondaryTiltAmplitude * secondaryTiltAmplitude * max(1.0 - secondaryWeight * secondaryWeight, 0.0);

    if (primaryWeight * rockCleavageGate > 1.0e-3) {
        uint3 primaryOriginCell;
        float3 primaryLocalFraction;
        splitRebaseInvariantCleavageCell(biasedVoxelCell, voxelFraction, 5u, 5u, uint3(401u, 719u, 263u), primaryOriginCell, primaryLocalFraction);

        float nearestDistanceSquared = 1.0e9;
        float secondDistanceSquared = 1.0e9;
        float3 nearestVector = float3(0.0, 0.0, 0.0);
        float3 secondVector = float3(1.0, 0.0, 0.0);
        uint3 nearestCellIdentifier = primaryOriginCell;
        for (int cellOffsetZ = -1; cellOffsetZ <= 1; ++cellOffsetZ) {
            for (int cellOffsetY = -1; cellOffsetY <= 1; ++cellOffsetY) {
                for (int cellOffsetX = -1; cellOffsetX <= 1; ++cellOffsetX) {
                    const uint3 neighborCell = primaryOriginCell + asuint(int3(cellOffsetX, cellOffsetY, cellOffsetZ));
                    const float3 featureOffset = float3(float(cellOffsetX), float(cellOffsetY), float(cellOffsetZ)) +
                                                 unpackCleavageCellJitter(surfaceGrainHashBits(neighborCell)) - primaryLocalFraction;
                    const float3 metricVector = float3(featureOffset.x, featureOffset.y * verticalAxisScale, featureOffset.z);
                    const float distanceSquared = dot(metricVector, metricVector);
                    if (distanceSquared < nearestDistanceSquared) {
                        secondDistanceSquared = nearestDistanceSquared; secondVector = nearestVector;
                        nearestDistanceSquared = distanceSquared; nearestVector = metricVector; nearestCellIdentifier = neighborCell;
                    } else if (distanceSquared < secondDistanceSquared) {
                        secondDistanceSquared = distanceSquared; secondVector = metricVector;
                    }
                }
            }
        }

        const float3 bisectorDifference = secondVector - nearestVector;
        const float bisectorLengthSquared = dot(bisectorDifference, bisectorDifference);
        const float3 bisectorNormalUnit = bisectorLengthSquared > 1.0e-8 ? (bisectorDifference * rsqrt(bisectorLengthSquared)) : float3(1.0, 0.0, 0.0);
        const float edgeDistance = max(dot(0.5 * (secondVector + nearestVector), bisectorNormalUnit), 0.0);
        const float footprintInCells = max(effectiveFootprintMeters, effectiveVerticalFootprintMeters * verticalAxisScale) * (1.0 / 1.60);
        float bevelWidth, facetInteriorWeight, creviceMask;
        evaluateCleavageBevelAndCrevice(edgeDistance, footprintInCells, 0.055, 0.045, 0.065, bevelWidth, facetInteriorWeight, creviceMask);
        const float4 facetChannels = unpackSignedCleavageChannels(surfaceGrainHashBits(nearestCellIdentifier ^ uint3(0x9E3779B9u, 0x85EBCA6Bu, 0xC2B2AE35u)));
        const float facetVerticalScale = lerp(lerp(1.0, 0.25, columnarFabricWeight), 1.35, beddedFabricWeight);
        const float3 facetTiltChart = float3(facetChannels.x, facetChannels.y * facetVerticalScale, facetChannels.z);
        const float3 crackLipGradient = -float3(bisectorNormalUnit.x, bisectorNormalUnit.y * verticalAxisScale, bisectorNormalUnit.z) * (0.20 * (1.0 - facetInteriorWeight) * min(1.0, 0.09 / bevelWidth));
        result.cleavageGradientChart += (facetTiltChart * facetInteriorWeight + crackLipGradient) * (primaryTiltAmplitude * primaryWeight);
        const float activePrimaryStrength = cliffEmphasis * rockCleavageGate * primaryWeight;
        const float primaryCreviceStrength = lerp(0.06, 0.22, slopeFactor) * rockCleavageGate * primaryWeight;
        result.albedoMultiplier *= (1.0 - primaryCreviceStrength * creviceMask) * (1.0 + 0.075 * activePrimaryStrength * facetInteriorWeight * facetChannels.w);
    }

    if (eyeDistanceMeters < 38.0 && effectiveFootprintMeters < 0.085 && secondaryWeight * rockCleavageGate > 1.0e-3) {
        accumulateCloseUpFractureChipsTwoDimensional(biasedVoxelCell, voxelFraction, surfaceNormalUnit,
            effectiveFootprintMeters, secondaryWeight, secondaryTiltAmplitude,
            lerp(0.03, 0.12, slopeFactor) * rockCleavageGate, result.cleavageGradientChart, result.albedoMultiplier);
    }
    return result;
}
