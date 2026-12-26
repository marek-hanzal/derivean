// Seam-free rebase-invariant symmetric dual-scale biplanar coordinate frame (Quilez 2020) shared once per fragment
// across all layered surface detail taps. Major and minor planes execute the identical axis-canonical projection rule:
// horizontal XZ uses the 37-degree macro rotation while vertical XY/ZY planes stay upright at 0 degrees.
#pragma once

#include "planet-surface/SurfaceStochasticLattice.slang"

struct PreparedAxisDetailPlane {
    float2 primaryFineCoordinate;
    float2 secondaryFineCoordinate;
    float2 fineDerivativeX;
    float2 fineDerivativeY;
    float2 macroCoordinate;
    float3 tangentHorizontal;
    float3 tangentVertical;
    float fineMipLevel;
    float macroMipLevel;
    float stochasticSecondaryWeight;
    float macroCosine;
    float macroSine;
    uint packedStochasticOrientations;
};

struct PreparedSurfaceDetailFrame {
    PreparedAxisDetailPlane majorPlane;
    PreparedAxisDetailPlane minorPlane;
    float2 majorParallaxStepCoordinate;
    float2 majorSunRateCoordinate;
    float3 eastTangentUnit;
    float3 radialUpUnit;
    float3 southTangentUnit;
    float fineStochasticFade;
    float macroBlendWeight;
    float minorPlaneWeight;
    float macroPatchVariation;
    float mediumPatchVariation;
    float eyeDistanceMeters;
    float sunHeightRisePerMeter;
    float microShadowFade;
};

float computeDetailMipLevel(float2 derivativeX, float2 derivativeY) {
    const float maximumLengthSquared = max(dot(derivativeX, derivativeX), dot(derivativeY, derivativeY));
    return max(0.5 * log2(max(maximumLengthSquared * 262144.0, 1.0)), 0.0);
}

// Smoothly blends oriented footprint derivatives into a matched-radius isotropic frame across [36, 48 m] so
// anisotropic filtering fades continuously with zero hard threshold switch and consistent primary/secondary LOD.
void isotropizeDetailDerivatives(
    float2 derivativeX, float2 derivativeY, float isotropicBlendWeight,
    out float2 filteredDerivativeXOut, out float2 filteredDerivativeYOut
) {
    filteredDerivativeXOut = derivativeX;
    filteredDerivativeYOut = derivativeY;
    if (isotropicBlendWeight <= 1.0e-4) {
        return;
    }
    const float lengthSquaredX = dot(derivativeX, derivativeX);
    const float lengthSquaredY = dot(derivativeY, derivativeY);
    if (max(lengthSquaredX, lengthSquaredY) <= 1.0e-14) {
        return;
    }
    const bool horizontalDominant = lengthSquaredX >= lengthSquaredY;
    const float2 dominantVector = horizontalDominant ? derivativeX : derivativeY;
    const float2 secondaryVector = horizontalDominant ? derivativeY : derivativeX;
    const float2 rawPerpendicular = float2(-dominantVector.y, dominantVector.x);
    const float2 alignedPerpendicular =
        dot(secondaryVector, rawPerpendicular) >= 0.0 ? rawPerpendicular : -rawPerpendicular;
    const float2 blendedSecondary = lerp(secondaryVector, alignedPerpendicular, isotropicBlendWeight);
    filteredDerivativeXOut = horizontalDominant ? derivativeX : blendedSecondary;
    filteredDerivativeYOut = horizontalDominant ? blendedSecondary : derivativeY;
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

void prepareAxisDetailPlane(
    int axisIndex, uint3 biasedVoxelCell, float3 voxelFraction, float inverseCellsPerMeter, float cellsPerMeter,
    float3 materialDerivativeX, float3 materialDerivativeY, float2 patchNoiseLocal, float fineStochasticFade,
    float macroBlendWeight, float isotropicBlendWeight, out PreparedAxisDetailPlane planeOut,
    out float2 fineRowHorizontalOut, out float2 fineRowVerticalOut
) {
    planeOut = (PreparedAxisDetailPlane)0;
    fineRowHorizontalOut = float2(0.0, 0.0);
    fineRowVerticalOut = float2(0.0, 0.0);

    uint2 planeCells;
    float2 planeLocal, planeDerivativeX, planeDerivativeY;
    bool isHorizontal;
    resolveAxisPlaneData(axisIndex, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, materialDerivativeX,
                         materialDerivativeY, planeCells, planeLocal, planeDerivativeX, planeDerivativeY,
                         planeOut.tangentHorizontal, planeOut.tangentVertical, isHorizontal);
    planeOut.macroCosine = isHorizontal ? 0.7986355 : 1.0;
    planeOut.macroSine = isHorizontal ? 0.6018150 : 0.0;

    float2 unusedHorizontal, unusedVertical;
    if (fineStochasticFade > 1.0e-4) {
        float2 rawFineCoordinate, rawFineDerivativeX, rawFineDerivativeY;
        float2 primaryOffset, secondaryOffset;
        projectRebaseInvariantPlaneCoordinate(
            planeCells, planeLocal, planeDerivativeX, planeDerivativeY, cellsPerMeter, 1.0 / 2.80, 1.0, 0.0,
            patchNoiseLocal * (isHorizontal ? 0.26 : 0.047), rawFineCoordinate, rawFineDerivativeX,
            rawFineDerivativeY, fineRowHorizontalOut, fineRowVerticalOut);
        planeOut.packedStochasticOrientations = evaluateRebaseInvariantSimplexStochasticPair(
            planeCells, planeLocal, cellsPerMeter, uint(axisIndex) * 97u + 31u, isHorizontal ? 7u : 1u,
            primaryOffset, secondaryOffset, planeOut.stochasticSecondaryWeight);
        const uint primaryOrientation = planeOut.packedStochasticOrientations & 7u;
        const uint secondaryOrientation = (planeOut.packedStochasticOrientations >> 3u) & 7u;
        planeOut.primaryFineCoordinate =
            frac(applyStochasticOrientation(rawFineCoordinate, primaryOrientation, false) + primaryOffset);
        planeOut.secondaryFineCoordinate =
            frac(applyStochasticOrientation(rawFineCoordinate, secondaryOrientation, false) + secondaryOffset);
        planeOut.fineMipLevel = computeDetailMipLevel(rawFineDerivativeX, rawFineDerivativeY);
        isotropizeDetailDerivatives(rawFineDerivativeX, rawFineDerivativeY, isotropicBlendWeight,
                                    planeOut.fineDerivativeX, planeOut.fineDerivativeY);
    }
    if (macroBlendWeight > 0.005) {
        float2 macroDerivativeX, macroDerivativeY;
        projectRebaseInvariantPlaneCoordinate(
            planeCells, planeLocal, planeDerivativeX, planeDerivativeY, cellsPerMeter, 1.0 / 14.0,
            planeOut.macroCosine, planeOut.macroSine, float2(0.0, 0.0), planeOut.macroCoordinate, macroDerivativeX,
            macroDerivativeY, unusedHorizontal, unusedVertical);
        planeOut.macroMipLevel = computeDetailMipLevel(macroDerivativeX, macroDerivativeY);
    }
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
    float2 biplanarWeights = max(float2(majorProjection, minorProjection) - 0.57735027, float2(0.0, 0.0));
    biplanarWeights /= max(biplanarWeights.x, 1.0e-6);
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
    frame.minorPlaneWeight = smoothstep(0.16, 0.50, rawMinorWeight) * 0.50;
    const float isotropicBlendWeight = smoothstep(36.0, 48.0, eyeDistanceMeters);

    if (frame.fineStochasticFade > 1.0e-4 || frame.macroBlendWeight > 0.005) {
        float2 majorRowHorizontal, majorRowVertical;
        prepareAxisDetailPlane(
            majorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, cellsPerMeter, materialDerivativeX,
            materialDerivativeY, patchNoiseLocal, frame.fineStochasticFade, frame.macroBlendWeight,
            isotropicBlendWeight, frame.majorPlane, majorRowHorizontal, majorRowVertical);
        if (frame.minorPlaneWeight > 0.005) {
            float2 unusedMinorRowHorizontal, unusedMinorRowVertical;
            prepareAxisDetailPlane(
                minorAxis, biasedVoxelCell, voxelFraction, inverseCellsPerMeter, cellsPerMeter, materialDerivativeX,
                materialDerivativeY, patchNoiseLocal, frame.fineStochasticFade, frame.macroBlendWeight,
                isotropicBlendWeight, frame.minorPlane, unusedMinorRowHorizontal, unusedMinorRowVertical);
        }
        if (frame.fineStochasticFade > 1.0e-4) {
            const float biplanarBisectorFade = saturate(1.0 - 2.0 * frame.minorPlaneWeight);
            const uint majorPrimaryOrientation = frame.majorPlane.packedStochasticOrientations & 7u;
            const float normalDotView = saturate(dot(solidMacroNormalUnit, viewDirectionUnit));
            const float parallaxDepth = 0.042 * (1.0 - smoothstep(13.0, 21.0, eyeDistanceMeters)) *
                                        smoothstep(0.10, 0.30, normalDotView) * biplanarBisectorFade;
            if (parallaxDepth > 1.0e-3) {
                const float2 viewPlane =
                    -float2(dot(viewDirectionChart, frame.majorPlane.tangentHorizontal),
                            dot(viewDirectionChart, frame.majorPlane.tangentVertical)) *
                    (parallaxDepth / max(normalDotView, 0.25));
                frame.majorParallaxStepCoordinate = applyStochasticOrientation(
                    float2(dot(majorRowHorizontal, viewPlane), dot(majorRowVertical, viewPlane)),
                    majorPrimaryOrientation, false);
            }
            const float normalDotSun = dot(solidMacroNormalUnit, sunDirectionUnit);
            const float2 sunPlane = float2(dot(sunDirectionChart, frame.majorPlane.tangentHorizontal),
                                           dot(sunDirectionChart, frame.majorPlane.tangentVertical));
            const float sunPlaneLength = length(sunPlane);
            const float simplexBisectorFade = saturate(1.0 - 2.0 * frame.majorPlane.stochasticSecondaryWeight);
            frame.microShadowFade = (normalDotSun > 0.04 && sunPlaneLength > 1.0e-3)
                ? ((1.0 - smoothstep(18.0, 28.0, eyeDistanceMeters)) * simplexBisectorFade * biplanarBisectorFade)
                : 0.0;
            if (frame.microShadowFade > 1.0e-3) {
                const float2 sunPlaneUnit = sunPlane / sunPlaneLength;
                frame.majorSunRateCoordinate = applyStochasticOrientation(
                    float2(dot(majorRowHorizontal, sunPlaneUnit), dot(majorRowVertical, sunPlaneUnit)),
                    majorPrimaryOrientation, false);
                frame.sunHeightRisePerMeter = normalDotSun / (max(sunPlaneLength, 0.08) * 0.042);
            }
        }
    }
    return frame;
}
