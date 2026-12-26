// Metal TBDR-optimized single-frame non-periodic simplex-triangle stochastic tiling (Deliot & Heitz 2019), dual-scale
// biplanar sampling (Quilez 2020), depth-free 3-step micro-parallax, and 2-tap height micro-shadowing for 7-layer
// 512x512 baked Texture2DArray pairs. Precomputes shared stochastic coordinates once per pixel for low register count.
#pragma once
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceRockFabrics.slang"

struct PreparedSurfaceDetailFrame {
    float2 majorFineCoordinate, majorFineDerivativeX, majorFineDerivativeY, secondaryFineCoordinate;
    float2 majorMacroCoordinate, minorFineCoordinate, majorParallaxStepCoordinate, majorSunRateCoordinate;
    float3 majorTangentHorizontal, majorTangentVertical, minorTangentHorizontal, minorTangentVertical;
    float3 eastTangentUnit, radialUpUnit, southTangentUnit;
    float majorFineMipLevel, majorMacroMipLevel, minorFineMipLevel, stochasticSecondaryWeight, macroBlendWeight, minorPlaneWeight;
    float macroPatchVariation, mediumPatchVariation, eyeDistanceMeters, sunHeightRisePerMeter, microShadowFade;
    float fineCosine, fineSine, macroCosine, macroSine, dipTiltSlope;
    uint packedStochasticOrientations;
};

struct BakedSurfaceDetailSample {
    float3 normalTiltChart;
    float height, cavityAmbientOcclusion, albedoModulation, roughnessOffset, toksvigVariance, edgeWear;
};

float computeDetailMipLevel(float2 derivativeX, float2 derivativeY) {
    return max(0.5 * log2(max(max(dot(derivativeX, derivativeX), dot(derivativeY, derivativeY)) * 262144.0, 1.0)), 0.0);
}

float2 samplePatchHashPair(uint2 latticeCell) {
    const uint hashBits = surfaceGrainHashBits(uint3(latticeCell.x, latticeCell.y, 173u));
    return float2(float((hashBits >> 8u) & 4095u), float((hashBits >> 20u) & 4095u)) * (2.0 / 4095.0) - 1.0;
}
float2 evaluateShiftedPatchNoisePairTwoDimensional(uint2 biasedHorizontalCells, float2 horizontalFraction, uint shiftBits, uint2 seedSalt, float2 latticeWarpOffset) {
    const float2 rawCoordinate = (float2(biasedHorizontalCells & ((1u << shiftBits) - 1u)) + horizontalFraction) * (1.0 / float(1u << shiftBits)) + latticeWarpOffset;
    const float2 cellCarry = floor(rawCoordinate), localFraction = rawCoordinate - cellCarry;
    const uint2 baseCell = (biasedHorizontalCells >> shiftBits) + asuint(int2(cellCarry)) + seedSalt;
    const float2 fade = localFraction * localFraction * localFraction * (localFraction * (6.0 * localFraction - 15.0) + 10.0);
    return lerp(lerp(samplePatchHashPair(baseCell), samplePatchHashPair(baseCell + uint2(1u, 0u)), fade.x),
        lerp(samplePatchHashPair(baseCell + uint2(0u, 1u)), samplePatchHashPair(baseCell + uint2(1u, 1u)), fade.x), fade.y);
}

float2 applyStochasticOrientation(float2 vectorValue, uint orientation, bool inverseTransform) {
    const float2 axisSigns = float2((orientation & 1u) != 0u ? -1.0 : 1.0, (orientation & 2u) != 0u ? -1.0 : 1.0);
    if (inverseTransform) { const float2 reflected = vectorValue * axisSigns; return (orientation & 4u) != 0u ? reflected.yx : reflected; }
    return ((orientation & 4u) != 0u ? vectorValue.yx : vectorValue) * axisSigns;
}

uint hashStochasticLatticeVertex(uint2 latticeVertex, uint axisSalt, uint orientationMask, out float2 coordinateOffsetOut) {
    const uint hashBits = surfaceGrainHashBits(uint3(latticeVertex.x, latticeVertex.y, axisSalt));
    coordinateOffsetOut = float2(float((hashBits >> 8u) & 4095u), float((hashBits >> 20u) & 4095u)) * (1.0 / 4096.0);
    return (hashBits >> 5u) & orientationMask;
}

uint evaluateRebaseInvariantSimplexStochasticPair(uint2 planeCells, float2 planeLocalMeters, float cellsPerMeter, uint axisSalt, uint orientationMask,
    float eyeDistanceMeters, out float2 primaryOffsetOut, out float2 secondaryOffsetOut, out float secondaryWeightOut) {
    const float simplexScale = 65536.0 / (cellsPerMeter * 5.6);
    const int2 rowHorizontalFixed = int2(round(float2(1.0, -0.57735027) * simplexScale)); const int rowVerticalFixedY = int(round(1.15470054 * simplexScale));
    const uint phaseHorizontalBits = asuint(rowHorizontalFixed.x) * planeCells.x + asuint(rowHorizontalFixed.y) * planeCells.y, phaseVerticalBits = asuint(rowVerticalFixedY) * planeCells.y;
    const float2 scaledLocal = planeLocalMeters * (cellsPerMeter / 65536.0);
    const float2 shifted = float2(float(phaseHorizontalBits & 65535u), float(phaseVerticalBits & 65535u)) * (1.0 / 65536.0) + float2(dot(float2(rowHorizontalFixed), scaledLocal), float(rowVerticalFixedY) * scaledLocal.y);
    const float2 carry = floor(shifted), simplexLocal = shifted - carry;
    const uint2 baseVertex = (uint2(phaseHorizontalBits >> 16u, phaseVerticalBits >> 16u) + asuint(int2(carry))) & 65535u;
    const bool lowerTriangle = (simplexLocal.x + simplexLocal.y) <= 1.0;
    const uint2 vertexFirst = lowerTriangle ? baseVertex : ((baseVertex + uint2(1u, 1u)) & 65535u), vertexSecond = (baseVertex + uint2(1u, 0u)) & 65535u, vertexThird = (baseVertex + uint2(0u, 1u)) & 65535u;
    const float weightFirst = lowerTriangle ? (1.0 - simplexLocal.x - simplexLocal.y) : (simplexLocal.x + simplexLocal.y - 1.0);
    const float weightSecond = lowerTriangle ? simplexLocal.x : (1.0 - simplexLocal.y), weightThird = lowerTriangle ? simplexLocal.y : (1.0 - simplexLocal.x);
    uint2 primaryVertex = weightFirst >= weightSecond ? vertexFirst : vertexSecond, secondaryVertex = weightFirst >= weightSecond ? vertexSecond : vertexFirst;
    float primaryWeight = max(weightFirst, weightSecond), secondaryWeight = min(weightFirst, weightSecond), tertiaryWeight = weightThird;
    if (weightThird > primaryWeight) { tertiaryWeight = secondaryWeight; secondaryVertex = primaryVertex; secondaryWeight = primaryWeight; primaryVertex = vertexThird; primaryWeight = weightThird; }
    else if (weightThird > secondaryWeight) { tertiaryWeight = secondaryWeight; secondaryVertex = vertexThird; secondaryWeight = weightThird; }
    const float primaryMargin = max(primaryWeight - tertiaryWeight, 0.0), secondaryMargin = max(secondaryWeight - tertiaryWeight, 0.0);
    const float primaryPower = (primaryMargin * primaryMargin) * (primaryMargin * primaryMargin), secondaryPower = (secondaryMargin * secondaryMargin) * (secondaryMargin * secondaryMargin);
    secondaryWeightOut = (secondaryPower / max(primaryPower + secondaryPower, 1.0e-8)) * (1.0 - smoothstep(36.0, 54.0, eyeDistanceMeters));
    const uint primaryOrientation = hashStochasticLatticeVertex(primaryVertex, axisSalt, orientationMask, primaryOffsetOut);
    secondaryOffsetOut = float2(0.0, 0.0);
    const uint secondaryOrientation = secondaryWeightOut > 0.08 ? hashStochasticLatticeVertex(secondaryVertex, axisSalt, orientationMask, secondaryOffsetOut) : 0u;
    return primaryOrientation | (secondaryOrientation << 3u);
}

void projectRebaseInvariantPlaneCoordinate(uint2 planeCells, float2 planeLocalMeters, float2 planeDerivativeX, float2 planeDerivativeY,
    float cellsPerMeter, float inverseWavelengthMeters, float rotationCosine, float rotationSine, float dipTiltSlope, float2 warpOffsetMeters,
    out float2 tileCoordinateOut, out float2 tileDerivativeXOut, out float2 tileDerivativeYOut, out float2 rowHorizontalOut, out float2 rowVerticalOut) {
    const float scaledInverseWavelength = inverseWavelengthMeters * (65536.0 / cellsPerMeter);
    const int2 rowHorizontalFixed = int2(round(float2(rotationCosine, -rotationSine) * scaledInverseWavelength));
    const int2 rowVerticalFixed = int2(round(float2(rotationSine + rotationCosine * dipTiltSlope, rotationCosine) * scaledInverseWavelength));
    const uint phaseHorizontalBits = asuint(rowHorizontalFixed.x) * planeCells.x + asuint(rowHorizontalFixed.y) * planeCells.y, phaseVerticalBits = asuint(rowVerticalFixed.x) * planeCells.x + asuint(rowVerticalFixed.y) * planeCells.y;
    rowHorizontalOut = float2(rowHorizontalFixed) * (cellsPerMeter / 65536.0); rowVerticalOut = float2(rowVerticalFixed) * (cellsPerMeter / 65536.0);
    const float2 localMeters = planeLocalMeters + warpOffsetMeters;
    tileCoordinateOut = frac(float2(float(phaseHorizontalBits & 65535u), float(phaseVerticalBits & 65535u)) * (1.0 / 65536.0) + float2(dot(rowHorizontalOut, localMeters), dot(rowVerticalOut, localMeters)));
    tileDerivativeXOut = float2(dot(rowHorizontalOut, planeDerivativeX), dot(rowVerticalOut, planeDerivativeX)); tileDerivativeYOut = float2(dot(rowHorizontalOut, planeDerivativeY), dot(rowVerticalOut, planeDerivativeY));
}

void resolveAxisPlaneData(int axisIndex, uint3 biasedVoxelCell, float3 voxelFraction, float inverseCellsPerMeter,
    float3 materialDerivativeX, float3 materialDerivativeY, float dipSlope, float2 crossStrike, out uint2 planeCellsOut, out float2 planeLocalOut,
    out float2 planeDerivativeXOut, out float2 planeDerivativeYOut, out float3 tangentHorizontalOut, out float3 tangentVerticalOut, out float dipOut, out bool horizontalOut) {
    horizontalOut = (axisIndex == 1);
    planeCellsOut = horizontalOut ? biasedVoxelCell.xz : (axisIndex == 0 ? biasedVoxelCell.zy : biasedVoxelCell.xy);
    planeLocalOut = (horizontalOut ? voxelFraction.xz : (axisIndex == 0 ? voxelFraction.zy : voxelFraction.xy)) * inverseCellsPerMeter;
    planeDerivativeXOut = horizontalOut ? materialDerivativeX.xz : (axisIndex == 0 ? materialDerivativeX.zy : materialDerivativeX.xy);
    planeDerivativeYOut = horizontalOut ? materialDerivativeY.xz : (axisIndex == 0 ? materialDerivativeY.zy : materialDerivativeY.xy);
    tangentHorizontalOut = (axisIndex == 0) ? float3(0.0, 0.0, 1.0) : float3(1.0, 0.0, 0.0);
    tangentVerticalOut = horizontalOut ? float3(0.0, 0.0, 1.0) : float3(0.0, 1.0, 0.0);
    dipOut = horizontalOut ? 0.0 : (dipSlope * (axisIndex == 0 ? crossStrike.y : crossStrike.x));
}

PreparedSurfaceDetailFrame prepareSurfaceDetailFrame(float3 voxelCoordinates, uint2 originCells, uint cellsPerMeterUnsigned,
    float3 materialDerivativeX, float3 materialDerivativeY, float3 solidMacroNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float eyeDistanceMeters, float4 packedGeologicalStructure, bool enableDipTilt) {
    PreparedSurfaceDetailFrame frame;
    const float3 voxelFloor = floor(voxelCoordinates), voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell = asuint(int3(voxelFloor)) + uint3(originCells.x, 0x40000000u, originCells.y) + uint3(0x40000000u, 0u, 0x40000000u);
    const float cellsPerMeter = float(max(cellsPerMeterUnsigned, 1u)), inverseCellsPerMeter = 1.0 / cellsPerMeter;
    frame.eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x); frame.radialUpUnit = radialUpUnit;
    frame.southTangentUnit = normalize(cross(frame.eastTangentUnit, radialUpUnit)); frame.eyeDistanceMeters = eyeDistanceMeters;
    const float3 surfaceNormalChart = float3(dot(solidMacroNormalUnit, frame.eastTangentUnit), dot(solidMacroNormalUnit, radialUpUnit), dot(solidMacroNormalUnit, frame.southTangentUnit));
    const float3 viewDirectionChart = float3(dot(viewDirectionUnit, frame.eastTangentUnit), dot(viewDirectionUnit, radialUpUnit), dot(viewDirectionUnit, frame.southTangentUnit));
    const float3 sunDirectionChart = float3(dot(sunDirectionUnit, frame.eastTangentUnit), dot(sunDirectionUnit, radialUpUnit), dot(sunDirectionUnit, frame.southTangentUnit));
    const float3 absoluteNormal = abs(surfaceNormalChart);
    const int majorAxis = (absoluteNormal.y >= absoluteNormal.x && absoluteNormal.y >= absoluteNormal.z) ? 1 : ((absoluteNormal.x >= absoluteNormal.z) ? 0 : 2);
    const int minorAxis = majorAxis == 1 ? (absoluteNormal.x >= absoluteNormal.z ? 0 : 2) : (majorAxis == 0 ? (absoluteNormal.y >= absoluteNormal.z ? 1 : 2) : (absoluteNormal.y >= absoluteNormal.x ? 1 : 0));
    float2 weights = max(float2(majorAxis == 1 ? absoluteNormal.y : (majorAxis == 0 ? absoluteNormal.x : absoluteNormal.z), minorAxis == 1 ? absoluteNormal.y : (minorAxis == 0 ? absoluteNormal.x : absoluteNormal.z)) - 0.18, float2(0.0, 0.0));
    weights = (weights * weights) * (weights * weights);
    const float rawMinorWeight = weights.y / max(weights.x + weights.y, 1.0e-5);
    frame.minorPlaneWeight = (rawMinorWeight > 0.18 && eyeDistanceMeters < 55.0) ? (smoothstep(0.18, 0.50, rawMinorWeight) * 0.50 * (1.0 - smoothstep(38.0, 55.0, eyeDistanceMeters))) : 0.0;

    const UnpackedGeologicalStructure geological = unpackGeologicalStructure(packedGeologicalStructure);
    const float2 strikeUnit = geological.strikeChartUnit, crossStrike = float2(-strikeUnit.y, strikeUnit.x);
    const float dipSlope = enableDipTilt ? clamp(sin(geological.beddingDipRadians), 0.0, 0.55) : 0.0;
    const float2 patchNoiseBroad = evaluateShiftedPatchNoisePairTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, 8u, uint2(709u, 941u), float2(0.0, 0.0));
    const float2 patchNoiseMedium = evaluateShiftedPatchNoisePairTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, 7u, uint2(313u, 619u), patchNoiseBroad * 0.38);
    const float2 patchNoiseLocal = evaluateShiftedPatchNoisePairTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, 6u, uint2(41u, 197u), patchNoiseBroad * 0.52 + patchNoiseMedium * 0.32);
    frame.mediumPatchVariation = clamp(patchNoiseLocal.x * 0.60 + patchNoiseMedium.y * 0.40, -1.0, 1.0);
    frame.macroPatchVariation = clamp(patchNoiseBroad.x * 0.45 + patchNoiseMedium.x * 0.38 + patchNoiseLocal.y * 0.17, -1.0, 1.0);
    frame.macroBlendWeight = clamp(lerp(0.24, 0.52, 0.5 + 0.5 * frame.macroPatchVariation), 0.20, 0.65) * (1.0 - smoothstep(85.0, 125.0, eyeDistanceMeters));

    uint2 majorCells; float2 majorLocal, majorDerivativeX, majorDerivativeY; bool majorHorizontal;
    resolveAxisPlaneData(majorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX, materialDerivativeY,
        dipSlope, crossStrike, majorCells, majorLocal, majorDerivativeX, majorDerivativeY, frame.majorTangentHorizontal, frame.majorTangentVertical, frame.dipTiltSlope, majorHorizontal);
    frame.fineCosine = majorHorizontal ? strikeUnit.x : 1.0; frame.fineSine = majorHorizontal ? strikeUnit.y : 0.0;
    const float macroAngleCosine = majorHorizontal ? 0.7986355 : 1.0, macroAngleSine = majorHorizontal ? 0.6018150 : 0.0;
    frame.macroCosine = frame.fineCosine * macroAngleCosine - frame.fineSine * macroAngleSine; frame.macroSine = frame.fineSine * macroAngleCosine + frame.fineCosine * macroAngleSine;

    float2 rawFineCoordinate, rawFineDerivativeX, rawFineDerivativeY, majorRowHorizontal, majorRowVertical, primaryOffset, secondaryOffset;
    projectRebaseInvariantPlaneCoordinate(majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 2.80, frame.fineCosine, frame.fineSine,
        frame.dipTiltSlope, patchNoiseLocal * (majorHorizontal ? 0.26 : 0.047), rawFineCoordinate, rawFineDerivativeX, rawFineDerivativeY, majorRowHorizontal, majorRowVertical);
    frame.packedStochasticOrientations = evaluateRebaseInvariantSimplexStochasticPair(majorCells, majorLocal, cellsPerMeter, uint(majorAxis) * 97u + 31u,
        majorHorizontal ? 7u : (enableDipTilt ? 1u : 3u), eyeDistanceMeters, primaryOffset, secondaryOffset, frame.stochasticSecondaryWeight);
    const uint primaryOrientation = frame.packedStochasticOrientations & 7u, secondaryOrientation = (frame.packedStochasticOrientations >> 3u) & 7u;
    frame.majorFineCoordinate = frac(applyStochasticOrientation(rawFineCoordinate, primaryOrientation, false) + primaryOffset);
    frame.majorFineDerivativeX = applyStochasticOrientation(rawFineDerivativeX, primaryOrientation, false); frame.majorFineDerivativeY = applyStochasticOrientation(rawFineDerivativeY, primaryOrientation, false);
    frame.secondaryFineCoordinate = frac(applyStochasticOrientation(rawFineCoordinate, secondaryOrientation, false) + secondaryOffset);
    frame.majorFineMipLevel = computeDetailMipLevel(rawFineDerivativeX, rawFineDerivativeY);

    frame.majorMacroCoordinate = float2(0.0, 0.0); frame.majorMacroMipLevel = 0.0; frame.minorFineCoordinate = float2(0.0, 0.0); frame.minorFineMipLevel = 0.0;
    frame.minorTangentHorizontal = frame.majorTangentHorizontal; frame.minorTangentVertical = frame.majorTangentVertical;
    float2 unusedHorizontal, unusedVertical;
    if (frame.macroBlendWeight > 0.02) {
        float2 macroDerivativeX, macroDerivativeY;
        projectRebaseInvariantPlaneCoordinate(majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 14.0, frame.macroCosine, frame.macroSine,
            frame.dipTiltSlope, float2(0.0, 0.0), frame.majorMacroCoordinate, macroDerivativeX, macroDerivativeY, unusedHorizontal, unusedVertical);
        frame.majorMacroMipLevel = computeDetailMipLevel(macroDerivativeX, macroDerivativeY);
    }
    if (frame.minorPlaneWeight > 0.001) {
        uint2 minorCells; float2 minorLocal, minorDerivativeX, minorDerivativeY, minorTileDerivativeX, minorTileDerivativeY; float minorDip; bool minorHorizontal;
        resolveAxisPlaneData(minorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX, materialDerivativeY,
            dipSlope, crossStrike, minorCells, minorLocal, minorDerivativeX, minorDerivativeY, frame.minorTangentHorizontal, frame.minorTangentVertical, minorDip, minorHorizontal);
        projectRebaseInvariantPlaneCoordinate(minorCells, minorLocal, minorDerivativeX, minorDerivativeY, cellsPerMeter, 1.0 / 2.80, minorHorizontal ? strikeUnit.x : 1.0,
            minorHorizontal ? strikeUnit.y : 0.0, minorDip, float2(0.0, 0.0), frame.minorFineCoordinate, minorTileDerivativeX, minorTileDerivativeY, unusedHorizontal, unusedVertical);
        frame.minorFineMipLevel = computeDetailMipLevel(minorTileDerivativeX, minorTileDerivativeY);
    }
    const float normalDotView = saturate(dot(solidMacroNormalUnit, viewDirectionUnit)), parallaxDepth = 0.042 * (1.0 - smoothstep(13.0, 21.0, eyeDistanceMeters)) * smoothstep(0.10, 0.30, normalDotView);
    const float2 viewPlane = -float2(dot(viewDirectionChart, frame.majorTangentHorizontal), dot(viewDirectionChart, frame.majorTangentVertical)) * (parallaxDepth / max(normalDotView, 0.25));
    frame.majorParallaxStepCoordinate = parallaxDepth > 1.0e-3 ? applyStochasticOrientation(float2(dot(majorRowHorizontal, viewPlane), dot(majorRowVertical, viewPlane)), primaryOrientation, false) : float2(0.0, 0.0);
    const float normalDotSun = dot(solidMacroNormalUnit, sunDirectionUnit); const float2 sunPlane = float2(dot(sunDirectionChart, frame.majorTangentHorizontal), dot(sunDirectionChart, frame.majorTangentVertical)); const float sunPlaneLength = length(sunPlane);
    frame.microShadowFade = (normalDotSun > 0.04 && sunPlaneLength > 1.0e-3) ? ((1.0 - smoothstep(18.0, 28.0, eyeDistanceMeters)) * (1.0 - frame.stochasticSecondaryWeight)) : 0.0;
    frame.majorSunRateCoordinate = frame.microShadowFade > 1.0e-3 ? applyStochasticOrientation(float2(dot(majorRowHorizontal, sunPlane / sunPlaneLength), dot(majorRowVertical, sunPlane / sunPlaneLength)), primaryOrientation, false) : float2(0.0, 0.0);
    frame.sunHeightRisePerMeter = frame.microShadowFade > 1.0e-3 ? (normalDotSun / (max(sunPlaneLength, 0.08) * 0.042)) : 1.0; return frame;
}

BakedSurfaceDetailSample decodePreparedDetailSample(float4 normalHeightCavity, float4 materialDetail,
    float3 tangentHorizontal, float3 tangentVertical, float rotationCosine, float rotationSine, float dipTiltSlope, uint orientation) {
    const float normalX = normalHeightCavity.r * 2.0 - 1.0, normalY = normalHeightCavity.g * 2.0 - 1.0;
    const float2 baseSlope = applyStochasticOrientation(float2(normalX, normalY) * rsqrt(max(1.0 - normalX * normalX - normalY * normalY, 0.04)), orientation, true);
    const float tiltVertical = -baseSlope.x * rotationSine + baseSlope.y * rotationCosine, tiltHorizontal = (baseSlope.x * rotationCosine + baseSlope.y * rotationSine) + tiltVertical * dipTiltSlope;
    BakedSurfaceDetailSample sample = { tiltHorizontal * tangentHorizontal + tiltVertical * tangentVertical, normalHeightCavity.b, normalHeightCavity.a, materialDetail.r, materialDetail.g, materialDetail.b, materialDetail.a };
    return sample;
}

BakedSurfaceDetailSample sampleDetailLayerAtLevel(Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, float2 coordinate, float layerIndex,
    float mipLevel, float3 tangentHorizontal, float3 tangentVertical, float rotationCosine, float rotationSine, float dipTiltSlope, uint orientation) {
    return decodePreparedDetailSample(normalHeightCavityArray.SampleLevel(float3(coordinate, layerIndex), mipLevel),
        materialDetailArray.SampleLevel(float3(coordinate, layerIndex), mipLevel), tangentHorizontal, tangentVertical, rotationCosine, rotationSine, dipTiltSlope, orientation);
}

void blendPreparedDetailSampleChannels(inout BakedSurfaceDetailSample destination, BakedSurfaceDetailSample source, float weight, float contrastGain) {
    destination.normalTiltChart = lerp(destination.normalTiltChart, source.normalTiltChart, weight) * contrastGain;
    destination.height = saturate(0.5 + (lerp(destination.height, source.height, weight) - 0.5) * contrastGain);
    destination.albedoModulation = saturate(0.5 + (lerp(destination.albedoModulation, source.albedoModulation, weight) - 0.5) * contrastGain);
    destination.cavityAmbientOcclusion = lerp(destination.cavityAmbientOcclusion, source.cavityAmbientOcclusion, weight); destination.roughnessOffset = lerp(destination.roughnessOffset, source.roughnessOffset, weight);
    destination.toksvigVariance = lerp(destination.toksvigVariance, source.toksvigVariance, weight); destination.edgeWear = lerp(destination.edgeWear, source.edgeWear, weight);
}

BakedSurfaceDetailSample samplePreparedDetailLayer(Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray,
    PreparedSurfaceDetailFrame frame, float layerIndex, float2 phaseOffsetCoordinate, float2 parallaxOffsetCoordinate) {
    const uint primaryOrientation = frame.packedStochasticOrientations & 7u; const float2 fineCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate + parallaxOffsetCoordinate);
    BakedSurfaceDetailSample result = (frame.eyeDistanceMeters < 42.0)
        ? decodePreparedDetailSample(normalHeightCavityArray.SampleGrad(float3(fineCoordinate, layerIndex), frame.majorFineDerivativeX, frame.majorFineDerivativeY),
            materialDetailArray.SampleGrad(float3(fineCoordinate, layerIndex), frame.majorFineDerivativeX, frame.majorFineDerivativeY), frame.majorTangentHorizontal, frame.majorTangentVertical, frame.fineCosine, frame.fineSine, frame.dipTiltSlope, primaryOrientation)
        : sampleDetailLayerAtLevel(normalHeightCavityArray, materialDetailArray, fineCoordinate, layerIndex, frame.majorFineMipLevel, frame.majorTangentHorizontal, frame.majorTangentVertical, frame.fineCosine, frame.fineSine, frame.dipTiltSlope, primaryOrientation);
    if (frame.stochasticSecondaryWeight > 0.08 && frame.eyeDistanceMeters < 54.0) {
        const uint secondaryOrientation = (frame.packedStochasticOrientations >> 3u) & 7u;
        const float2 secondaryParallax = applyStochasticOrientation(applyStochasticOrientation(parallaxOffsetCoordinate, primaryOrientation, true), secondaryOrientation, false);
        const float blendWeight = saturate((frame.stochasticSecondaryWeight - 0.08) * (1.0 / 0.84));
        blendPreparedDetailSampleChannels(result, sampleDetailLayerAtLevel(normalHeightCavityArray, materialDetailArray, frac(frame.secondaryFineCoordinate + phaseOffsetCoordinate + secondaryParallax),
            layerIndex, frame.majorFineMipLevel, frame.majorTangentHorizontal, frame.majorTangentVertical, frame.fineCosine, frame.fineSine, frame.dipTiltSlope, secondaryOrientation),
            blendWeight, min(rsqrt(max((1.0 - blendWeight) * (1.0 - blendWeight) + blendWeight * blendWeight, 0.5)), 1.28));
    }
    if (frame.macroBlendWeight > 0.02) {
        const BakedSurfaceDetailSample macroSample = sampleDetailLayerAtLevel(normalHeightCavityArray, materialDetailArray, frac(frame.majorMacroCoordinate + phaseOffsetCoordinate),
            layerIndex, frame.majorMacroMipLevel, frame.majorTangentHorizontal, frame.majorTangentVertical, frame.macroCosine, frame.macroSine, frame.dipTiltSlope, 0u);
        const float macroWeight = frame.macroBlendWeight;
        result.normalTiltChart = result.normalTiltChart * (1.0 - 0.35 * macroWeight) + macroSample.normalTiltChart * (0.60 * macroWeight);
        result.height = lerp(result.height, macroSample.height, macroWeight * 0.55); result.cavityAmbientOcclusion = lerp(result.cavityAmbientOcclusion, macroSample.cavityAmbientOcclusion, macroWeight * 0.70);
        result.albedoModulation = lerp(result.albedoModulation, macroSample.albedoModulation, macroWeight * 0.65); result.roughnessOffset = lerp(result.roughnessOffset, macroSample.roughnessOffset, macroWeight * 0.60);
        result.toksvigVariance = lerp(result.toksvigVariance, macroSample.toksvigVariance, macroWeight * 0.50); result.edgeWear = max(result.edgeWear * (1.0 - 0.30 * macroWeight), macroSample.edgeWear * 0.55);
    }
    if (frame.minorPlaneWeight > 0.001) {
        blendPreparedDetailSampleChannels(result, sampleDetailLayerAtLevel(normalHeightCavityArray, materialDetailArray, frac(frame.minorFineCoordinate + phaseOffsetCoordinate),
            layerIndex, frame.minorFineMipLevel, frame.minorTangentHorizontal, frame.minorTangentVertical, frame.fineCosine, frame.fineSine, 0.0, 0u), frame.minorPlaneWeight, 1.0);
    }
    return result;
}

float2 evaluateSingleDominantMicroParallax(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame, float layerIndex, float2 phaseOffsetCoordinate) {
    if (dot(frame.majorParallaxStepCoordinate, frame.majorParallaxStepCoordinate) <= 1.0e-10) return float2(0.0, 0.0);
    const float2 baseCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate);
    const float heightOne = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.28, layerIndex), frame.majorFineMipLevel).b, heightTwo = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.62, layerIndex), frame.majorFineMipLevel).b;
    const float heightThree = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.94, layerIndex), frame.majorFineMipLevel).b; float hitFraction = 0.94;
    if (heightOne >= 0.72) hitFraction = 0.28 * saturate((1.0 - heightOne) / 0.28);
    else if (heightTwo >= 0.38) hitFraction = lerp(0.28, 0.62, max(0.72 - heightOne, 1.0e-4) / (max(0.72 - heightOne, 1.0e-4) + max(heightTwo - 0.38, 0.0)));
    else if (heightThree >= 0.06) hitFraction = lerp(0.62, 0.94, max(0.38 - heightTwo, 1.0e-4) / (max(0.38 - heightTwo, 1.0e-4) + max(heightThree - 0.06, 0.0)));
    return frame.majorParallaxStepCoordinate * hitFraction;
}

float evaluateSingleDominantHeightMicroShadow(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame, float layerIndex, float2 phaseOffsetCoordinate, float2 parallaxOffsetCoordinate, float centerHeight) {
    if (frame.microShadowFade <= 1.0e-3) return 1.0;
    const float2 centerCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate + parallaxOffsetCoordinate);
    const float nearOcclusion = saturate((normalHeightCavityArray.SampleLevel(float3(centerCoordinate + frame.majorSunRateCoordinate * 0.025, layerIndex), frame.majorFineMipLevel).b - centerHeight - 0.025 * frame.sunHeightRisePerMeter) * 4.5);
    const float farOcclusion = saturate((normalHeightCavityArray.SampleLevel(float3(centerCoordinate + frame.majorSunRateCoordinate * 0.070, layerIndex), frame.majorFineMipLevel).b - centerHeight - 0.070 * frame.sunHeightRisePerMeter) * 3.2);
    return clamp(1.0 - max(nearOcclusion, farOcclusion * 0.85) * 0.82 * frame.microShadowFade, 0.18, 1.0);
}
