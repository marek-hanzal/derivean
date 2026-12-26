// Seam-free rebase-invariant dual-scale biplanar coordinate frame (Quilez 2020) shared once per fragment across all
// layered surface detail taps. Fine coordinates stay globally axis-aligned across every chunk edge and CDLOD split;
// macro coordinates use a fixed global 37-degree horizontal rotation and upright vertical alignment.
#pragma once

#include "planet-surface/SurfaceStochasticLattice.slang"

struct PreparedSurfaceDetailFrame {
    float2 majorFineCoordinate;
    float2 majorFineDerivativeX;
    float2 majorFineDerivativeY;
    float2 secondaryFineCoordinate;
    float2 majorMacroCoordinate;
    float2 minorFineCoordinate;
    float2 majorParallaxStepCoordinate;
    float2 majorSunRateCoordinate;
    float3 majorTangentHorizontal;
    float3 majorTangentVertical;
    float3 minorTangentHorizontal;
    float3 minorTangentVertical;
    float3 eastTangentUnit;
    float3 radialUpUnit;
    float3 southTangentUnit;
    float majorFineMipLevel;
    float majorMacroMipLevel;
    float minorFineMipLevel;
    float stochasticSecondaryWeight;
    float fineStochasticFade;
    float macroBlendWeight;
    float minorPlaneWeight;
    float macroPatchVariation;
    float mediumPatchVariation;
    float eyeDistanceMeters;
    float sunHeightRisePerMeter;
    float microShadowFade;
    float macroCosine;
    float macroSine;
    uint packedStochasticOrientations;
};

float computeDetailMipLevel(float2 derivativeX, float2 derivativeY) {
    const float maximumLengthSquared = max(dot(derivativeX, derivativeX), dot(derivativeY, derivativeY));
    return max(0.5 * log2(max(maximumLengthSquared * 262144.0, 1.0)), 0.0);
}

void resolveAxisPlaneData(
    int axisIndex, uint3 biasedVoxelCell, float3 voxelFraction, float inverseCellsPerMeter, float3 materialDerivativeX,
    float3 materialDerivativeY, out uint2 planeCellsOut, out float2 planeLocalOut, out float2 planeDerivativeXOut,
    out float2 planeDerivativeYOut, out float3 tangentHorizontalOut, out float3 tangentVerticalOut,
    out bool horizontalOut
) {
    horizontalOut = (axisIndex == 1);
    planeCellsOut = horizontalOut ? biasedVoxelCell.xz : (axisIndex == 0 ? biasedVoxelCell.zy : biasedVoxelCell.xy);
    planeLocalOut =
        (horizontalOut ? voxelFraction.xz : (axisIndex == 0 ? voxelFraction.zy : voxelFraction.xy)) *
        inverseCellsPerMeter;
    planeDerivativeXOut =
        horizontalOut ? materialDerivativeX.xz : (axisIndex == 0 ? materialDerivativeX.zy : materialDerivativeX.xy);
    planeDerivativeYOut =
        horizontalOut ? materialDerivativeY.xz : (axisIndex == 0 ? materialDerivativeY.zy : materialDerivativeY.xy);
    tangentHorizontalOut = (axisIndex == 0) ? float3(0.0, 0.0, 1.0) : float3(1.0, 0.0, 0.0);
    tangentVerticalOut = horizontalOut ? float3(0.0, 0.0, 1.0) : float3(0.0, 1.0, 0.0);
}

PreparedSurfaceDetailFrame prepareSurfaceDetailFrame(
    float3 voxelCoordinates, uint2 originCells, uint cellsPerMeterUnsigned, float3 materialDerivativeX,
    float3 materialDerivativeY, float3 solidMacroNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float eyeDistanceMeters
) {
    PreparedSurfaceDetailFrame frame = (PreparedSurfaceDetailFrame)0;
    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell =
        asuint(int3(voxelFloor)) + uint3(originCells.x, 0x40000000u, originCells.y) + uint3(0x40000000u, 0u, 0x40000000u);
    const float cellsPerMeter = float(max(cellsPerMeterUnsigned, 1u));
    const float inverseCellsPerMeter = 1.0 / cellsPerMeter;
    frame.eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    frame.radialUpUnit = radialUpUnit;
    frame.southTangentUnit = normalize(cross(frame.eastTangentUnit, radialUpUnit));
    frame.eyeDistanceMeters = eyeDistanceMeters;
    frame.sunHeightRisePerMeter = 1.0;

    const float3 surfaceNormalChart = float3(dot(solidMacroNormalUnit, frame.eastTangentUnit),
                                             dot(solidMacroNormalUnit, radialUpUnit),
                                             dot(solidMacroNormalUnit, frame.southTangentUnit));
    const float3 viewDirectionChart = float3(dot(viewDirectionUnit, frame.eastTangentUnit),
                                             dot(viewDirectionUnit, radialUpUnit),
                                             dot(viewDirectionUnit, frame.southTangentUnit));
    const float3 sunDirectionChart = float3(dot(sunDirectionUnit, frame.eastTangentUnit),
                                            dot(sunDirectionUnit, radialUpUnit),
                                            dot(sunDirectionUnit, frame.southTangentUnit));
    const float3 absoluteNormal = abs(surfaceNormalChart);
    const int majorAxis = (absoluteNormal.y >= absoluteNormal.x && absoluteNormal.y >= absoluteNormal.z)
        ? 1
        : ((absoluteNormal.x >= absoluteNormal.z) ? 0 : 2);
    const int minorAxis = majorAxis == 1
        ? (absoluteNormal.x >= absoluteNormal.z ? 0 : 2)
        : (majorAxis == 0 ? (absoluteNormal.y >= absoluteNormal.z ? 1 : 2) : (absoluteNormal.y >= absoluteNormal.x ? 1 : 0));
    const float majorProjection =
        majorAxis == 1 ? absoluteNormal.y : (majorAxis == 0 ? absoluteNormal.x : absoluteNormal.z);
    const float minorProjection =
        minorAxis == 1 ? absoluteNormal.y : (minorAxis == 0 ? absoluteNormal.x : absoluteNormal.z);
    float2 biplanarWeights = max(float2(majorProjection, minorProjection) - 0.18, float2(0.0, 0.0));
    biplanarWeights = (biplanarWeights * biplanarWeights) * (biplanarWeights * biplanarWeights);
    const float rawMinorWeight = biplanarWeights.y / max(biplanarWeights.x + biplanarWeights.y, 1.0e-5);

    const float2 patchNoiseBroad = evaluateShiftedPatchNoisePairTwoDimensional(
        biasedVoxelCell.xz, voxelFraction.xz, 8u, uint2(709u, 941u), float2(0.0, 0.0));
    const float2 patchNoiseMedium = evaluateShiftedPatchNoisePairTwoDimensional(
        biasedVoxelCell.xz, voxelFraction.xz, 7u, uint2(313u, 619u), patchNoiseBroad * 0.38);
    const float2 patchNoiseLocal = evaluateShiftedPatchNoisePairTwoDimensional(
        biasedVoxelCell.xz, voxelFraction.xz, 6u, uint2(41u, 197u), patchNoiseBroad * 0.52 + patchNoiseMedium * 0.32);
    frame.mediumPatchVariation = clamp(patchNoiseLocal.x * 0.60 + patchNoiseMedium.y * 0.40, -1.0, 1.0);
    frame.macroPatchVariation =
        clamp(patchNoiseBroad.x * 0.45 + patchNoiseMedium.x * 0.38 + patchNoiseLocal.y * 0.17, -1.0, 1.0);

    const float transitionToMacro = smoothstep(42.0, 68.0, eyeDistanceMeters);
    frame.fineStochasticFade = 1.0 - transitionToMacro;
    const float baseMacroWeight = clamp(lerp(0.24, 0.52, 0.5 + 0.5 * frame.macroPatchVariation), 0.20, 0.65);
    const float macroFarFade = 1.0 - smoothstep(110.0, 175.0, eyeDistanceMeters);
    frame.macroBlendWeight = lerp(baseMacroWeight, 1.0, transitionToMacro) * macroFarFade;
    frame.minorPlaneWeight = smoothstep(0.16, 0.50, rawMinorWeight) * 0.50 * frame.fineStochasticFade;

    uint2 majorCells;
    float2 majorLocal, majorDerivativeX, majorDerivativeY;
    bool majorHorizontal;
    resolveAxisPlaneData(majorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX,
                         materialDerivativeY, majorCells, majorLocal, majorDerivativeX, majorDerivativeY,
                         frame.majorTangentHorizontal, frame.majorTangentVertical, majorHorizontal);
    frame.minorTangentHorizontal = frame.majorTangentHorizontal;
    frame.minorTangentVertical = frame.majorTangentVertical;
    frame.macroCosine = majorHorizontal ? 0.7986355 : 1.0;
    frame.macroSine = majorHorizontal ? 0.6018150 : 0.0;

    float2 unusedHorizontal, unusedVertical;
    if (frame.fineStochasticFade > 1.0e-4) {
        float2 rawFineCoordinate, rawFineDerivativeX, rawFineDerivativeY, majorRowHorizontal, majorRowVertical;
        float2 primaryOffset, secondaryOffset;
        projectRebaseInvariantPlaneCoordinate(
            majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 2.80, 1.0, 0.0,
            patchNoiseLocal * (majorHorizontal ? 0.26 : 0.047), rawFineCoordinate, rawFineDerivativeX,
            rawFineDerivativeY, majorRowHorizontal, majorRowVertical);
        frame.packedStochasticOrientations = evaluateRebaseInvariantSimplexStochasticPair(
            majorCells, majorLocal, cellsPerMeter, uint(majorAxis) * 97u + 31u, majorHorizontal ? 7u : 1u,
            primaryOffset, secondaryOffset, frame.stochasticSecondaryWeight);
        const uint primaryOrientation = frame.packedStochasticOrientations & 7u;
        const uint secondaryOrientation = (frame.packedStochasticOrientations >> 3u) & 7u;
        frame.majorFineCoordinate =
            frac(applyStochasticOrientation(rawFineCoordinate, primaryOrientation, false) + primaryOffset);
        frame.majorFineDerivativeX = applyStochasticOrientation(rawFineDerivativeX, primaryOrientation, false);
        frame.majorFineDerivativeY = applyStochasticOrientation(rawFineDerivativeY, primaryOrientation, false);
        frame.secondaryFineCoordinate =
            frac(applyStochasticOrientation(rawFineCoordinate, secondaryOrientation, false) + secondaryOffset);
        frame.majorFineMipLevel = computeDetailMipLevel(rawFineDerivativeX, rawFineDerivativeY);

        const float normalDotView = saturate(dot(solidMacroNormalUnit, viewDirectionUnit));
        const float parallaxDepth =
            0.042 * (1.0 - smoothstep(13.0, 21.0, eyeDistanceMeters)) * smoothstep(0.10, 0.30, normalDotView);
        if (parallaxDepth > 1.0e-3) {
            const float2 viewPlane =
                -float2(dot(viewDirectionChart, frame.majorTangentHorizontal),
                        dot(viewDirectionChart, frame.majorTangentVertical)) *
                (parallaxDepth / max(normalDotView, 0.25));
            frame.majorParallaxStepCoordinate = applyStochasticOrientation(
                float2(dot(majorRowHorizontal, viewPlane), dot(majorRowVertical, viewPlane)), primaryOrientation, false);
        }
        const float normalDotSun = dot(solidMacroNormalUnit, sunDirectionUnit);
        const float2 sunPlane = float2(dot(sunDirectionChart, frame.majorTangentHorizontal),
                                       dot(sunDirectionChart, frame.majorTangentVertical));
        const float sunPlaneLength = length(sunPlane);
        frame.microShadowFade = (normalDotSun > 0.04 && sunPlaneLength > 1.0e-3)
            ? ((1.0 - smoothstep(18.0, 28.0, eyeDistanceMeters)) * (1.0 - frame.stochasticSecondaryWeight))
            : 0.0;
        if (frame.microShadowFade > 1.0e-3) {
            const float2 sunPlaneUnit = sunPlane / sunPlaneLength;
            frame.majorSunRateCoordinate = applyStochasticOrientation(
                float2(dot(majorRowHorizontal, sunPlaneUnit), dot(majorRowVertical, sunPlaneUnit)), primaryOrientation,
                false);
            frame.sunHeightRisePerMeter = normalDotSun / (max(sunPlaneLength, 0.08) * 0.042);
        }
    }
    if (frame.macroBlendWeight > 0.005) {
        float2 macroDerivativeX, macroDerivativeY;
        projectRebaseInvariantPlaneCoordinate(
            majorCells, majorLocal, majorDerivativeX, majorDerivativeY, cellsPerMeter, 1.0 / 14.0, frame.macroCosine,
            frame.macroSine, float2(0.0, 0.0), frame.majorMacroCoordinate, macroDerivativeX, macroDerivativeY,
            unusedHorizontal, unusedVertical);
        frame.majorMacroMipLevel = computeDetailMipLevel(macroDerivativeX, macroDerivativeY);
    }
    if (frame.minorPlaneWeight > 0.001) {
        uint2 minorCells;
        float2 minorLocal, minorDerivativeX, minorDerivativeY, minorTileDerivativeX, minorTileDerivativeY;
        bool minorHorizontal;
        resolveAxisPlaneData(minorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX,
                             materialDerivativeY, minorCells, minorLocal, minorDerivativeX, minorDerivativeY,
                             frame.minorTangentHorizontal, frame.minorTangentVertical, minorHorizontal);
        projectRebaseInvariantPlaneCoordinate(
            minorCells, minorLocal, minorDerivativeX, minorDerivativeY, cellsPerMeter, 1.0 / 2.80, 1.0, 0.0,
            float2(0.0, 0.0), frame.minorFineCoordinate, minorTileDerivativeX, minorTileDerivativeY,
            unusedHorizontal, unusedVertical);
        frame.minorFineMipLevel = computeDetailMipLevel(minorTileDerivativeX, minorTileDerivativeY);
    }
    return frame;
}
