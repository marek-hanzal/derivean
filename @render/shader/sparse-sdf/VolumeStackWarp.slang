// VolumeStack Pass 1: Anisotropic 3D stratigraphic domain warp, dipping homocline/limb bedding tilt, asymmetric
// overturned folds with strike plunge, dipping discontinuous fault throws, and radial uplift strata bending.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"

struct StratigraphicWarpSample {
    float3 warpedChartPointMeters;
    float3 strikeChartUnit;
    float3 dipChartUnit;
    float stratigraphicElevationMeters;
    float stratigraphicDepthBelowReferenceMeters;
    float stratigraphicHeightOffsetMeters;
    float3 stratigraphicGradientChart;
    float dipExposure;
    float faultProximity;
};

float evaluateNyquistGate(float wavelengthMeters, float filterWidthMeters) {
    if (wavelengthMeters <= 1.0e-4) {
        return 0.0;
    }
    const float ratio = filterWidthMeters / wavelengthMeters;
    return 1.0 - smoothstep(0.22, 0.50, ratio);
}

StratigraphicWarpSample evaluateStratigraphicWarp3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                    GpuColumnContextCell columnContext,
                                                    GpuGeologicalStackRecipe recipe, float filterWidthMeters) {
    const float2 rawStrike = columnContext.axesChartVectors.xy;
    const float strikeLength = length(rawStrike);
    const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
    const float2 dipHorizontal = float2(-strikeHorizontal.y, strikeHorizontal.x);
    const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
    const float3 dipUnit = float3(dipHorizontal.x, 0.0, dipHorizontal.y);

    const float fabricStrength =
        saturate(columnContext.tectonicAndClimate.w * max(recipe.pass1Anisotropy.z, 0.0));
    const float signedStrain = columnContext.tectonicAndClimate.x;
    const float strainMagnitude = abs(signedStrain);
    const float convergenceSign = signedStrain < 0.0 ? -1.0 : 1.0;

    // Nested 3-octave anisotropic 3D domain warp breaking geometric regularity along strike and bedding planes.
    float3 warpOffsetMeters = float3(0.0, 0.0, 0.0);
    const float verticalCoupling = saturate(recipe.pass1Anisotropy.y);
    const float macroAmplitude = recipe.pass1UpliftAndMacroWarp.w *
                                 evaluateNyquistGate(recipe.pass1WarpMesoMicro.x, filterWidthMeters);
    if (macroAmplitude > 1.0e-4) {
        const float macroWavelength = max(recipe.pass1WarpMesoMicro.x, 1.0);
        const float3 macroSamplePoint = chartPointMeters * (1.0 - 0.35 * fabricStrength * abs(strikeUnit));
        const float warpOffsetX = evaluateWorldLockedNoiseSigned(grid, macroSamplePoint, macroWavelength, 0x11A3B1u);
        const float warpOffsetY = evaluateWorldLockedNoiseSigned(grid, macroSamplePoint, macroWavelength, 0x22C5D3u);
        const float warpOffsetZ = evaluateWorldLockedNoiseSigned(grid, macroSamplePoint, macroWavelength, 0x33E7F5u);
        warpOffsetMeters += float3(warpOffsetX, warpOffsetY * verticalCoupling, warpOffsetZ) * macroAmplitude;
    }

    const float mesoAmplitude = recipe.pass1WarpMesoMicro.y *
                                evaluateNyquistGate(recipe.pass1WarpMesoMicro.z, filterWidthMeters);
    if (mesoAmplitude > 1.0e-4) {
        const float mesoWavelength = max(recipe.pass1WarpMesoMicro.z, 0.5);
        const float3 mesoPoint = chartPointMeters + warpOffsetMeters * 0.65;
        const float warpOffsetX = evaluateWorldLockedNoiseSigned(grid, mesoPoint, mesoWavelength, 0x44A119u);
        const float warpOffsetY = evaluateWorldLockedNoiseSigned(grid, mesoPoint, mesoWavelength, 0x55B22Bu);
        const float warpOffsetZ = evaluateWorldLockedNoiseSigned(grid, mesoPoint, mesoWavelength, 0x66C33Du);
        warpOffsetMeters += float3(warpOffsetX, warpOffsetY * verticalCoupling, warpOffsetZ) * mesoAmplitude;
    }

    const float microAmplitude = recipe.pass1WarpMesoMicro.w *
                                 evaluateNyquistGate(recipe.pass1Anisotropy.x, filterWidthMeters);
    if (microAmplitude > 1.0e-4) {
        const float microWavelength = max(recipe.pass1Anisotropy.x, 0.25);
        const float3 microPoint = chartPointMeters + warpOffsetMeters;
        const float warpOffsetX = evaluateWorldLockedNoiseSigned(grid, microPoint, microWavelength, 0x77D44Fu);
        const float warpOffsetY = evaluateWorldLockedNoiseSigned(grid, microPoint, microWavelength, 0x88E561u);
        const float warpOffsetZ = evaluateWorldLockedNoiseSigned(grid, microPoint, microWavelength, 0x99F673u);
        warpOffsetMeters += float3(warpOffsetX, warpOffsetY * verticalCoupling, warpOffsetZ) * microAmplitude;
    }

    const float3 warpedPoint = chartPointMeters + warpOffsetMeters;
    const float alongDipMeters = dot(warpedPoint, dipUnit);
    const float alongStrikeMeters = dot(warpedPoint, strikeUnit);

    float strataOffsetMeters = warpOffsetMeters.y;
    float dipDerivative = 0.0;
    float strikeDerivative = 0.0;

    // Regional bedding tilt and optional macro dipping fold limb modulation.
    const float tiltRadians = recipe.pass1TiltAndFold.x;
    if (abs(tiltRadians) > 1.0e-4) {
        const float tiltSlope = tan(clamp(tiltRadians, -1.25, 1.25));
        const float limbWavelength = recipe.pass1TiltAndFold.y;
        if (limbWavelength > 1.0) {
            const float limbPhase = evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, dipUnit, limbWavelength);
            const float limbWave = sin(limbPhase);
            const float limbScale = limbWavelength * (1.0 / 6.28318530718);
            strataOffsetMeters += tiltSlope * limbScale * limbWave;
            dipDerivative += tiltSlope * cos(limbPhase);
        } else {
            strataOffsetMeters += tiltSlope * alongDipMeters;
            dipDerivative += tiltSlope;
        }
    }

    // Asymmetric tectonic fold train with gentle along-strike plunge.
    const float strainGain = 1.0 + strainMagnitude * max(recipe.pass1UpliftAndMacroWarp.x, 0.0) * 0.45;
    const float foldAmplitude = recipe.pass1TiltAndFold.z * strainGain *
                                evaluateNyquistGate(recipe.pass1TiltAndFold.w, filterWidthMeters);
    if (foldAmplitude > 1.0e-4 && recipe.pass1TiltAndFold.w > 1.0) {
        const float foldWavelength = recipe.pass1TiltAndFold.w;
        const float plungePhase =
            evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, strikeUnit, foldWavelength * 2.75);
        const float basePhase =
            evaluateWorldLockedAxisPhaseRadians(grid, warpedPoint, dipUnit, foldWavelength) + 0.32 * sin(plungePhase);
        const float asymmetry = clamp(recipe.pass1FaultAndStrain.x * convergenceSign, -0.75, 0.75);
        const float skewedPhase = basePhase + asymmetry * sin(basePhase);
        const float foldWave = sin(skewedPhase);
        strataOffsetMeters += foldAmplitude * foldWave;
        const float phaseRate = 6.28318530718 / foldWavelength;
        const float skewedDerivative = cos(skewedPhase) * (1.0 + asymmetry * cos(basePhase));
        dipDerivative += foldAmplitude * phaseRate * skewedDerivative;
        strikeDerivative += foldAmplitude * (0.32 * cos(plungePhase) * (6.28318530718 / (foldWavelength * 2.75))) *
                            skewedDerivative;
    }

    // Dipping discontinuous fault planes producing step offsets across strata.
    float faultProximity = 0.0;
    const float faultSpacing = recipe.pass1FaultAndStrain.y;
    const float faultThrow = recipe.pass1FaultAndStrain.w;
    if (faultSpacing > 1.0 && abs(faultThrow) > 1.0e-3) {
        const float faultDipTangent = tan(clamp(recipe.pass1FaultAndStrain.z, 0.15, 1.42));
        const float faultCoordinate =
            alongDipMeters + (warpedPoint.y - columnContext.elevationAndWater.y) / max(faultDipTangent, 0.15);
        const float faultCell = floor(faultCoordinate / faultSpacing);
        const float faultLocal = frac(faultCoordinate / faultSpacing);
        const float distanceToPlane = min(faultLocal, 1.0 - faultLocal) * faultSpacing;
        faultProximity = 1.0 - smoothstep(0.15, 1.40, distanceToPlane);
        const float throwDirection = (frac(sin(faultCell * 12.9898 + 4.1414) * 43758.5453) > 0.5) ? 1.0 : -1.0;
        const float smoothedStep = smoothstep(0.0, 0.08, faultLocal) - 0.5;
        strataOffsetMeters += faultThrow * throwDirection * smoothedStep;
    }

    // Radial uplift strata bending (impact rims, domes, and central peaks).
    const float radialUpliftGain = recipe.pass1UpliftAndMacroWarp.y;
    if (abs(radialUpliftGain) > 1.0e-4) {
        const float localRelief = columnContext.elevationAndWater.x - columnContext.elevationAndWater.y;
        strataOffsetMeters += radialUpliftGain * (localRelief + recipe.pass1UpliftAndMacroWarp.z);
    }

    const float referenceTopMeters =
        columnContext.elevationAndWater.y + recipe.pass2Horizons.y;
    const float stratigraphicElevationMeters = chartPointMeters.y + strataOffsetMeters;
    const float depthBelowReferenceMeters = referenceTopMeters - stratigraphicElevationMeters;

    const float3 rawGradient = float3(0.0, 1.0, 0.0) + dipDerivative * dipUnit + strikeDerivative * strikeUnit;
    const float gradientLength = max(length(rawGradient), 1.0e-4);

    StratigraphicWarpSample sample;
    sample.warpedChartPointMeters = warpedPoint;
    sample.strikeChartUnit = strikeUnit;
    sample.dipChartUnit = dipUnit;
    sample.stratigraphicElevationMeters = stratigraphicElevationMeters;
    sample.stratigraphicDepthBelowReferenceMeters = depthBelowReferenceMeters;
    sample.stratigraphicHeightOffsetMeters = strataOffsetMeters;
    sample.stratigraphicGradientChart = rawGradient / gradientLength;
    sample.dipExposure = saturate(length(float2(dipDerivative, strikeDerivative)));
    sample.faultProximity = faultProximity;
    return sample;
}
