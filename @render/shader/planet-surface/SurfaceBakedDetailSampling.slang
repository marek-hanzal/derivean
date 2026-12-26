// Metal TBDR-optimized single-frame non-periodic dual-scale rotated biplanar sampling (Quilez 2020; Deliot & Heitz
// 2019), depth-free 3-step micro-parallax occlusion mapping, and 2-tap height micro-shadowing for 7-layer 512x512
// baked Texture2DArray pairs. Precomputes shared tile coordinates once per pixel to minimize live fragment registers.
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceRockFabrics.slang"

struct PreparedSurfaceDetailFrame {
    float2 majorFineCoordinate, majorFineDerivativeX, majorFineDerivativeY;
    float2 majorMacroCoordinate, minorFineCoordinate;
    float2 majorParallaxStepCoordinate, majorSunRateCoordinate;
    float3 majorTangentHorizontal, majorTangentVertical;
    float3 minorTangentHorizontal, minorTangentVertical;
    float3 eastTangentUnit, radialUpUnit, southTangentUnit;
    float majorFineMipLevel, majorMacroMipLevel, minorFineMipLevel;
    float macroBlendWeight, minorPlaneWeight;
    float eyeDistanceMeters, sunHeightRisePerMeter, microShadowFade;
    float fineCosine, fineSine, macroCosine, macroSine, dipTiltSlope;
};

struct BakedSurfaceDetailSample {
    float3 normalTiltChart;
    float height, cavityAmbientOcclusion, albedoModulation, roughnessOffset;
    float toksvigVariance, edgeWear;
};

BakedSurfaceDetailSample makeNeutralBakedSurfaceDetailSample() {
    BakedSurfaceDetailSample sample = {float3(0.0, 0.0, 0.0), 0.5, 1.0, 0.5, 0.5, 0.0, 0.0};
    return sample;
}

float computeDetailMipLevel(float2 derivativeX, float2 derivativeY) {
    return max(0.5 * log2(max(max(dot(derivativeX, derivativeX), dot(derivativeY, derivativeY)) * 262144.0, 1.0)), 0.0);
}

float evaluateDetailBreakupNoiseTwoDimensional(uint2 biasedHorizontalCells, float2 horizontalFraction, uint2 seedSalt) {
    const uint2 baseCell = (biasedHorizontalCells >> 5u) + seedSalt;
    const float2 localFraction = (float2(biasedHorizontalCells & 31u) + horizontalFraction) * (1.0 / 32.0);
    const float2 fade = localFraction * localFraction * (3.0 - 2.0 * localFraction);
    const float sampleZeroZero = surfaceGrainHash(uint3(baseCell.x, baseCell.y, 173u));
    const float sampleOneZero = surfaceGrainHash(uint3(baseCell.x + 1u, baseCell.y, 173u));
    const float sampleZeroOne = surfaceGrainHash(uint3(baseCell.x, baseCell.y + 1u, 173u));
    const float sampleOneOne = surfaceGrainHash(uint3(baseCell.x + 1u, baseCell.y + 1u, 173u));
    return lerp(lerp(sampleZeroZero, sampleOneZero, fade.x), lerp(sampleZeroOne, sampleOneOne, fade.x), fade.y) * 2.0 - 1.0;
}

void projectRebaseInvariantPlaneCoordinate(uint2 planeCells, float2 planeLocalMeters, float2 planeDerivativeX, float2 planeDerivativeY,
    float cellsPerMeter, float inverseWavelengthMeters, float rotationCosine, float rotationSine, float dipTiltSlope,
    float2 warpOffsetMeters, out float2 tileCoordinateOut, out float2 tileDerivativeXOut, out float2 tileDerivativeYOut,
    out float2 rowHorizontalOut, out float2 rowVerticalOut) {
    const float fixedScale = 65536.0 / cellsPerMeter;
    const int2 rowHorizontalFixed = int2(round(float2(rotationCosine, -rotationSine) * (inverseWavelengthMeters * fixedScale)));
    const int2 rowVerticalFixed = int2(round(float2(rotationSine + rotationCosine * dipTiltSlope, rotationCosine) * (inverseWavelengthMeters * fixedScale)));
    const uint phaseHorizontalBits = asuint(rowHorizontalFixed.x) * planeCells.x + asuint(rowHorizontalFixed.y) * planeCells.y;
    const uint phaseVerticalBits = asuint(rowVerticalFixed.x) * planeCells.x + asuint(rowVerticalFixed.y) * planeCells.y;
    const float2 integerPhase = float2(float(phaseHorizontalBits & 65535u), float(phaseVerticalBits & 65535u)) * (1.0 / 65536.0);
    rowHorizontalOut = float2(rowHorizontalFixed) * (cellsPerMeter / 65536.0);
    rowVerticalOut = float2(rowVerticalFixed) * (cellsPerMeter / 65536.0);
    const float2 localMeters = planeLocalMeters + warpOffsetMeters;
    tileCoordinateOut = frac(integerPhase + float2(dot(rowHorizontalOut, localMeters), dot(rowVerticalOut, localMeters)));
    tileDerivativeXOut = float2(dot(rowHorizontalOut, planeDerivativeX), dot(rowVerticalOut, planeDerivativeX));
    tileDerivativeYOut = float2(dot(rowHorizontalOut, planeDerivativeY), dot(rowVerticalOut, planeDerivativeY));
}

void resolveAxisPlaneData(int axisIndex, uint3 biasedVoxelCell, float3 voxelFraction, float inverseCellsPerMeter,
    float3 materialDerivativeX, float3 materialDerivativeY, float dipSlope, float2 crossStrike,
    out uint2 planeCellsOut, out float2 planeLocalOut, out float2 planeDerivativeXOut, out float2 planeDerivativeYOut,
    out float3 tangentHorizontalOut, out float3 tangentVerticalOut, out float dipOut, out bool horizontalOut) {
    if (axisIndex == 1) {
        planeCellsOut = biasedVoxelCell.xz; planeLocalOut = voxelFraction.xz * inverseCellsPerMeter;
        planeDerivativeXOut = materialDerivativeX.xz; planeDerivativeYOut = materialDerivativeY.xz;
        tangentHorizontalOut = float3(1.0, 0.0, 0.0); tangentVerticalOut = float3(0.0, 0.0, 1.0); dipOut = 0.0; horizontalOut = true;
    } else if (axisIndex == 0) {
        planeCellsOut = biasedVoxelCell.zy; planeLocalOut = voxelFraction.zy * inverseCellsPerMeter;
        planeDerivativeXOut = materialDerivativeX.zy; planeDerivativeYOut = materialDerivativeY.zy;
        tangentHorizontalOut = float3(0.0, 0.0, 1.0); tangentVerticalOut = float3(0.0, 1.0, 0.0); dipOut = dipSlope * crossStrike.y; horizontalOut = false;
    } else {
        planeCellsOut = biasedVoxelCell.xy; planeLocalOut = voxelFraction.xy * inverseCellsPerMeter;
        planeDerivativeXOut = materialDerivativeX.xy; planeDerivativeYOut = materialDerivativeY.xy;
        tangentHorizontalOut = float3(1.0, 0.0, 0.0); tangentVerticalOut = float3(0.0, 1.0, 0.0); dipOut = dipSlope * crossStrike.x; horizontalOut = false;
    }
}

PreparedSurfaceDetailFrame prepareSurfaceDetailFrame(
    float3 voxelCoordinates, uint2 originCells, uint cellsPerMeterUnsigned, float3 materialDerivativeX,
    float3 materialDerivativeY, float3 solidMacroNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float eyeDistanceMeters, float4 packedGeologicalStructure, bool enableDipTilt
) {
    PreparedSurfaceDetailFrame frame;
    const float3 voxelFloor = floor(voxelCoordinates), voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell = asuint(int3(voxelFloor)) + uint3(originCells.x, 0x40000000u, originCells.y) + uint3(0x40000000u, 0u, 0x40000000u);
    const float cellsPerMeter = float(max(cellsPerMeterUnsigned, 1u)), inverseCellsPerMeter = 1.0 / cellsPerMeter;
    frame.eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    frame.radialUpUnit = radialUpUnit;
    frame.southTangentUnit = normalize(cross(frame.eastTangentUnit, radialUpUnit));
    frame.eyeDistanceMeters = eyeDistanceMeters;

    const float3 surfaceNormalChart = float3(dot(solidMacroNormalUnit, frame.eastTangentUnit), dot(solidMacroNormalUnit, radialUpUnit), dot(solidMacroNormalUnit, frame.southTangentUnit));
    const float3 viewDirectionChart = float3(dot(viewDirectionUnit, frame.eastTangentUnit), dot(viewDirectionUnit, radialUpUnit), dot(viewDirectionUnit, frame.southTangentUnit));
    const float3 sunDirectionChart = float3(dot(sunDirectionUnit, frame.eastTangentUnit), dot(sunDirectionUnit, radialUpUnit), dot(sunDirectionUnit, frame.southTangentUnit));
    const float3 absoluteNormal = abs(surfaceNormalChart);
    const int majorAxis = (absoluteNormal.y >= absoluteNormal.x && absoluteNormal.y >= absoluteNormal.z) ? 1 : ((absoluteNormal.x >= absoluteNormal.z) ? 0 : 2);
    const int minorAxis = majorAxis == 1 ? (absoluteNormal.x >= absoluteNormal.z ? 0 : 2) : (majorAxis == 0 ? (absoluteNormal.y >= absoluteNormal.z ? 1 : 2) : (absoluteNormal.y >= absoluteNormal.x ? 1 : 0));
    const float majorMagnitude = majorAxis == 1 ? absoluteNormal.y : (majorAxis == 0 ? absoluteNormal.x : absoluteNormal.z);
    const float minorMagnitude = minorAxis == 1 ? absoluteNormal.y : (minorAxis == 0 ? absoluteNormal.x : absoluteNormal.z);
    float2 weights = max(float2(majorMagnitude, minorMagnitude) - 0.18, float2(0.0, 0.0));
    weights = (weights * weights) * (weights * weights);
    const float rawMinorWeight = weights.y / max(weights.x + weights.y, 1.0e-5);
    frame.minorPlaneWeight = rawMinorWeight > 0.12 ? (smoothstep(0.12, 0.50, rawMinorWeight) * 0.50) : 0.0;

    const UnpackedGeologicalStructure geological = unpackGeologicalStructure(packedGeologicalStructure);
    const float2 strikeUnit = geological.strikeChartUnit, crossStrike = float2(-strikeUnit.y, strikeUnit.x);
    const float dipSlope = enableDipTilt ? clamp(sin(geological.beddingDipRadians), 0.0, 0.55) : 0.0;
    const float2 macroWarp = float2(
        evaluateDetailBreakupNoiseTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, uint2(41u, 197u)),
        evaluateDetailBreakupNoiseTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, uint2(313u, 619u))) * 0.28;
    const float macroPatch = evaluateDetailBreakupNoiseTwoDimensional(biasedVoxelCell.xz, voxelFraction.xz, uint2(709u, 941u));
    frame.macroBlendWeight = clamp(lerp(0.24, 0.52, 0.5 + 0.5 * macroPatch), 0.20, 0.65) * (1.0 - smoothstep(95.0, 145.0, eyeDistanceMeters));

    uint2 majorCells; float2 majorLocal, majorDerivativeX, majorDerivativeY; bool majorHorizontal;
    resolveAxisPlaneData(majorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX, materialDerivativeY,
        dipSlope, crossStrike, majorCells, majorLocal, majorDerivativeX, majorDerivativeY, frame.majorTangentHorizontal, frame.majorTangentVertical, frame.dipTiltSlope, majorHorizontal);
    frame.fineCosine = majorHorizontal ? strikeUnit.x : 1.0; frame.fineSine = majorHorizontal ? strikeUnit.y : 0.0;
    const float macroAngleCosine = majorHorizontal ? 0.7986355 : 1.0, macroAngleSine = majorHorizontal ? 0.6018150 : 0.0;
    frame.macroCosine = frame.fineCosine * macroAngleCosine - frame.fineSine * macroAngleSine;
    frame.macroSine = frame.fineSine * macroAngleCosine + frame.fineCosine * macroAngleSine;

    float2 majorRowHorizontal, majorRowVertical;
    projectRebaseInvariantPlaneCoordinate(majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 1.35, frame.fineCosine, frame.fineSine,
        frame.dipTiltSlope, majorHorizontal ? macroWarp : (macroWarp * 0.18), frame.majorFineCoordinate, frame.majorFineDerivativeX, frame.majorFineDerivativeY, majorRowHorizontal, majorRowVertical);
    frame.majorFineMipLevel = computeDetailMipLevel(frame.majorFineDerivativeX, frame.majorFineDerivativeY);

    frame.majorMacroCoordinate = float2(0.0, 0.0); frame.majorMacroMipLevel = 0.0;
    if (frame.macroBlendWeight > 0.02) {
        float2 macroDerivativeX, macroDerivativeY, unusedHorizontal, unusedVertical;
        projectRebaseInvariantPlaneCoordinate(majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 7.5, frame.macroCosine, frame.macroSine,
            frame.dipTiltSlope, float2(0.0, 0.0), frame.majorMacroCoordinate, macroDerivativeX, macroDerivativeY, unusedHorizontal, unusedVertical);
        frame.majorMacroMipLevel = computeDetailMipLevel(macroDerivativeX, macroDerivativeY);
    }

    frame.minorFineCoordinate = float2(0.0, 0.0); frame.minorFineMipLevel = 0.0;
    frame.minorTangentHorizontal = frame.majorTangentHorizontal; frame.minorTangentVertical = frame.majorTangentVertical;
    if (frame.minorPlaneWeight > 0.001) {
        uint2 minorCells; float2 minorLocal, minorDerivativeX, minorDerivativeY, minorTileDerivativeX, minorTileDerivativeY, unusedHorizontal, unusedVertical; float minorDip; bool minorHorizontal;
        resolveAxisPlaneData(minorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX, materialDerivativeY,
            dipSlope, crossStrike, minorCells, minorLocal, minorDerivativeX, minorDerivativeY, frame.minorTangentHorizontal, frame.minorTangentVertical, minorDip, minorHorizontal);
        projectRebaseInvariantPlaneCoordinate(minorCells, minorLocal, minorDerivativeX, minorDerivativeY, cellsPerMeter, 1.0 / 1.35,
            minorHorizontal ? strikeUnit.x : 1.0, minorHorizontal ? strikeUnit.y : 0.0, minorDip, float2(0.0, 0.0),
            frame.minorFineCoordinate, minorTileDerivativeX, minorTileDerivativeY, unusedHorizontal, unusedVertical);
        frame.minorFineMipLevel = computeDetailMipLevel(minorTileDerivativeX, minorTileDerivativeY);
    }

    const float normalDotView = saturate(dot(solidMacroNormalUnit, viewDirectionUnit));
    const float parallaxDepth = 0.042 * (1.0 - smoothstep(13.0, 21.0, eyeDistanceMeters)) * smoothstep(0.10, 0.30, normalDotView);
    const float2 viewPlane = -float2(dot(viewDirectionChart, frame.majorTangentHorizontal), dot(viewDirectionChart, frame.majorTangentVertical)) * (parallaxDepth / max(normalDotView, 0.25));
    frame.majorParallaxStepCoordinate = parallaxDepth > 1.0e-3 ? float2(dot(majorRowHorizontal, viewPlane), dot(majorRowVertical, viewPlane)) : float2(0.0, 0.0);

    const float normalDotSun = dot(solidMacroNormalUnit, sunDirectionUnit);
    const float2 sunPlane = float2(dot(sunDirectionChart, frame.majorTangentHorizontal), dot(sunDirectionChart, frame.majorTangentVertical));
    const float sunPlaneLength = length(sunPlane);
    frame.microShadowFade = (normalDotSun > 0.04 && sunPlaneLength > 1.0e-3) ? (1.0 - smoothstep(18.0, 28.0, eyeDistanceMeters)) : 0.0;
    frame.majorSunRateCoordinate = frame.microShadowFade > 1.0e-3 ? float2(dot(majorRowHorizontal, sunPlane / sunPlaneLength), dot(majorRowVertical, sunPlane / sunPlaneLength)) : float2(0.0, 0.0);
    frame.sunHeightRisePerMeter = frame.microShadowFade > 1.0e-3 ? (normalDotSun / (max(sunPlaneLength, 0.08) * 0.042)) : 1.0;
    return frame;
}

BakedSurfaceDetailSample decodePreparedDetailSample(float4 normalHeightCavity, float4 materialDetail,
    float3 tangentHorizontal, float3 tangentVertical, float rotationCosine, float rotationSine, float dipTiltSlope) {
    const float normalX = normalHeightCavity.r * 2.0 - 1.0, normalY = normalHeightCavity.g * 2.0 - 1.0;
    const float inverseNormalZ = rsqrt(max(1.0 - normalX * normalX - normalY * normalY, 0.04));
    const float slopeHorizontal = normalX * inverseNormalZ, slopeVertical = normalY * inverseNormalZ;
    const float tiltVertical = -slopeHorizontal * rotationSine + slopeVertical * rotationCosine;
    const float tiltHorizontal = (slopeHorizontal * rotationCosine + slopeVertical * rotationSine) + tiltVertical * dipTiltSlope;
    BakedSurfaceDetailSample sample = {
        tiltHorizontal * tangentHorizontal + tiltVertical * tangentVertical,
        normalHeightCavity.b, normalHeightCavity.a, materialDetail.r, materialDetail.g, materialDetail.b, materialDetail.a
    };
    return sample;
}

BakedSurfaceDetailSample samplePreparedDetailLayer(Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray,
    PreparedSurfaceDetailFrame frame, float layerIndex, float2 phaseOffsetCoordinate, float2 parallaxOffsetCoordinate) {
    const float2 fineCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate + parallaxOffsetCoordinate);
    BakedSurfaceDetailSample result;
    if (frame.eyeDistanceMeters < 75.0) {
        result = decodePreparedDetailSample(
            normalHeightCavityArray.SampleGrad(float3(fineCoordinate, layerIndex), frame.majorFineDerivativeX, frame.majorFineDerivativeY),
            materialDetailArray.SampleGrad(float3(fineCoordinate, layerIndex), frame.majorFineDerivativeX, frame.majorFineDerivativeY),
            frame.majorTangentHorizontal, frame.majorTangentVertical, frame.fineCosine, frame.fineSine, frame.dipTiltSlope);
    } else {
        result = decodePreparedDetailSample(
            normalHeightCavityArray.SampleLevel(float3(fineCoordinate, layerIndex), frame.majorFineMipLevel),
            materialDetailArray.SampleLevel(float3(fineCoordinate, layerIndex), frame.majorFineMipLevel),
            frame.majorTangentHorizontal, frame.majorTangentVertical, frame.fineCosine, frame.fineSine, frame.dipTiltSlope);
    }
    if (frame.macroBlendWeight > 0.02) {
        const float2 macroCoordinate = frac(frame.majorMacroCoordinate + phaseOffsetCoordinate);
        const BakedSurfaceDetailSample macroSample = decodePreparedDetailSample(
            normalHeightCavityArray.SampleLevel(float3(macroCoordinate, layerIndex), frame.majorMacroMipLevel),
            materialDetailArray.SampleLevel(float3(macroCoordinate, layerIndex), frame.majorMacroMipLevel),
            frame.majorTangentHorizontal, frame.majorTangentVertical, frame.macroCosine, frame.macroSine, frame.dipTiltSlope);
        const float macroWeight = frame.macroBlendWeight;
        result.normalTiltChart = result.normalTiltChart * (1.0 - 0.35 * macroWeight) + macroSample.normalTiltChart * (0.60 * macroWeight);
        result.height = lerp(result.height, macroSample.height, macroWeight * 0.55); result.cavityAmbientOcclusion = lerp(result.cavityAmbientOcclusion, macroSample.cavityAmbientOcclusion, macroWeight * 0.70);
        result.albedoModulation = lerp(result.albedoModulation, macroSample.albedoModulation, macroWeight * 0.65); result.roughnessOffset = lerp(result.roughnessOffset, macroSample.roughnessOffset, macroWeight * 0.60);
        result.toksvigVariance = lerp(result.toksvigVariance, macroSample.toksvigVariance, macroWeight * 0.50); result.edgeWear = max(result.edgeWear * (1.0 - 0.30 * macroWeight), macroSample.edgeWear * 0.55);
    }
    if (frame.minorPlaneWeight > 0.001) {
        const float2 minorCoordinate = frac(frame.minorFineCoordinate + phaseOffsetCoordinate);
        const BakedSurfaceDetailSample minorSample = decodePreparedDetailSample(
            normalHeightCavityArray.SampleLevel(float3(minorCoordinate, layerIndex), frame.minorFineMipLevel),
            materialDetailArray.SampleLevel(float3(minorCoordinate, layerIndex), frame.minorFineMipLevel),
            frame.minorTangentHorizontal, frame.minorTangentVertical, frame.fineCosine, frame.fineSine, 0.0);
        const float minorWeight = frame.minorPlaneWeight;
        result.normalTiltChart = lerp(result.normalTiltChart, minorSample.normalTiltChart, minorWeight);
        result.height = lerp(result.height, minorSample.height, minorWeight); result.cavityAmbientOcclusion = lerp(result.cavityAmbientOcclusion, minorSample.cavityAmbientOcclusion, minorWeight);
        result.albedoModulation = lerp(result.albedoModulation, minorSample.albedoModulation, minorWeight); result.roughnessOffset = lerp(result.roughnessOffset, minorSample.roughnessOffset, minorWeight);
        result.toksvigVariance = lerp(result.toksvigVariance, minorSample.toksvigVariance, minorWeight); result.edgeWear = lerp(result.edgeWear, minorSample.edgeWear, minorWeight);
    }
    return result;
}

float2 evaluateSingleDominantMicroParallax(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame,
    float layerIndex, float2 phaseOffsetCoordinate) {
    if (dot(frame.majorParallaxStepCoordinate, frame.majorParallaxStepCoordinate) <= 1.0e-10) return float2(0.0, 0.0);
    const float2 baseCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate);
    const float heightOne = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.28, layerIndex), frame.majorFineMipLevel).b;
    const float heightTwo = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.62, layerIndex), frame.majorFineMipLevel).b;
    const float heightThree = normalHeightCavityArray.SampleLevel(float3(baseCoordinate + frame.majorParallaxStepCoordinate * 0.94, layerIndex), frame.majorFineMipLevel).b;
    float hitFraction = 0.94;
    if (heightOne >= 0.72) hitFraction = 0.28 * saturate((1.0 - heightOne) / 0.28);
    else if (heightTwo >= 0.38) hitFraction = lerp(0.28, 0.62, max(0.72 - heightOne, 1.0e-4) / (max(0.72 - heightOne, 1.0e-4) + max(heightTwo - 0.38, 0.0)));
    else if (heightThree >= 0.06) hitFraction = lerp(0.62, 0.94, max(0.38 - heightTwo, 1.0e-4) / (max(0.38 - heightTwo, 1.0e-4) + max(heightThree - 0.06, 0.0)));
    return frame.majorParallaxStepCoordinate * hitFraction;
}

float evaluateSingleDominantHeightMicroShadow(Sampler2DArray normalHeightCavityArray, PreparedSurfaceDetailFrame frame,
    float layerIndex, float2 phaseOffsetCoordinate, float2 parallaxOffsetCoordinate, float centerHeight) {
    if (frame.microShadowFade <= 1.0e-3) return 1.0;
    const float2 centerCoordinate = frac(frame.majorFineCoordinate + phaseOffsetCoordinate + parallaxOffsetCoordinate);
    const float nearOcclusion = saturate((normalHeightCavityArray.SampleLevel(float3(centerCoordinate + frame.majorSunRateCoordinate * 0.025, layerIndex), frame.majorFineMipLevel).b - centerHeight - 0.025 * frame.sunHeightRisePerMeter) * 4.5);
    const float farOcclusion = saturate((normalHeightCavityArray.SampleLevel(float3(centerCoordinate + frame.majorSunRateCoordinate * 0.070, layerIndex), frame.majorFineMipLevel).b - centerHeight - 0.070 * frame.sunHeightRisePerMeter) * 3.2);
    return clamp(1.0 - max(nearOcclusion, farOcclusion * 0.85) * 0.82 * frame.microShadowFade, 0.18, 1.0);
}
