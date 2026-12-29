// Rebase-invariant, analytically filter-width anti-aliased multi-scale triplanar procedural microstructure evaluator
// spanning 0.08 m to 40 m wavelengths combining self-similar 3D gradient fBm, biplanar Voronoi (Worley 1996)
// angular rock cleavage facets and irregular fracture borders, sedimentary bedding ledges, anisotropic wind drifts,
// Toksvig (2005) sub-pixel variance folding, micro-cavity AO, grazing micro-shadowing, and ice-crystal glints.
// References: Worley (1996); Perlin (2002); Toksvig (2005); Mikkelsen (2010, 2020); Quilez (2020) (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceMicrostructureFields.slang"
#include "planet-surface/SurfaceMicrostructureTable.slang"

struct SurfaceTriplanarMicrostructureSample {
    float combinedMicroHeight;
    float3 chartSpaceHeightGradient;
    float cavityAmbientOcclusion;
    float directHeightMicroShadow;
    float albedoGrainSignal;
    float roughnessDelta;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
};

// Accumulates physically scaled self-similar fractal micro-relief with organic clast/tuft mounding.
void accumulateFractalClastOctave(
    float4 primaryField, float4 conjugateField, float bandWeight, float reliefScale, float granularClastWeight,
    float heightScale, float metricHeightMeters, float cavityScale, inout float heightAccumulated,
    inout float3 gradientAccumulated, inout float clastCavitySignal
) {
    if (reliefScale <= 1.0e-3) {
        return;
    }
    const float combinedValue = primaryField.x * 0.68 + conjugateField.x * 0.32;
    const float3 combinedGradient = primaryField.yzw * 0.68 + conjugateField.yzw * 0.32;
    const float positiveMound = max(combinedValue + 0.15, 0.0);
    const float clastValue = positiveMound * positiveMound - 0.18;
    const float3 clastGradient = combinedGradient * (2.0 * positiveMound);

    heightAccumulated += lerp(combinedValue, clastValue, granularClastWeight) * (heightScale * reliefScale);
    gradientAccumulated += lerp(combinedGradient, clastGradient, granularClastWeight) * (metricHeightMeters * reliefScale);
    clastCavitySignal += (1.0 - smoothstep(-0.62, 0.15, combinedValue)) * (0.45 + 0.55 * granularClastWeight) *
                         bandWeight * cavityScale;
}

void resolveDominantBiplanarAxes(float3 absoluteNormal, out int majorAxisOut, out int minorAxisOut,
                                 out float majorWeightOut, out float minorWeightOut) {
    majorAxisOut = (absoluteNormal.y >= absoluteNormal.x && absoluteNormal.y >= absoluteNormal.z)
        ? 1
        : (absoluteNormal.x >= absoluteNormal.z ? 0 : 2);
    minorAxisOut = majorAxisOut == 1
        ? (absoluteNormal.x >= absoluteNormal.z ? 0 : 2)
        : (majorAxisOut == 0 ? (absoluteNormal.y >= absoluteNormal.z ? 1 : 2)
                             : (absoluteNormal.y >= absoluteNormal.x ? 1 : 0));
    const float majorProjection =
        majorAxisOut == 1 ? absoluteNormal.y : (majorAxisOut == 0 ? absoluteNormal.x : absoluteNormal.z);
    const float minorProjection =
        minorAxisOut == 1 ? absoluteNormal.y : (minorAxisOut == 0 ? absoluteNormal.x : absoluteNormal.z);
    const float rawMinor = smoothstep(0.24, 0.72, minorProjection / max(majorProjection, 1.0e-5)) * 0.50;
    minorWeightOut = rawMinor;
    majorWeightOut = 1.0 - rawMinor;
}

SurfaceTriplanarMicrostructureSample evaluateSurfaceTriplanarMicrostructure(
    SurfaceMicrostructureParameters parameters, float3 materialCoordinatesMeters, uint4 surfaceGrid,
    float3 surfaceNormalChartUnit, float3 sunDirectionChartUnit, float3 viewDirectionChartUnit,
    float stratigraphicBandPhase, float stratigraphicHeightMeters, float3 stratigraphicGradientDirectionChart,
    float stratigraphicDipExposure, float vertexFractureProximity, float horizontalFootprintMeters,
    float stratigraphicFootprintMeters, float isotropicFootprintMeters, float eyeDistanceMeters, float snowIceCover
) {
    const float cellsPerMeter = float(max(surfaceGrid.z, 1u));
    const float3 voxelCoordinates = materialCoordinatesMeters * cellsPerMeter;
    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell =
        asuint(int3(voxelFloor)) + uint3(surfaceGrid.x, 0x40000000u, surfaceGrid.y) +
        uint3(0x40000000u, 0u, 0x40000000u);

    const float3 absoluteNormal = abs(surfaceNormalChartUnit);
    const float horizontalPlaneShare = saturate(absoluteNormal.y);
    const float steepWallShare = saturate(1.0 - horizontalPlaneShare * horizontalPlaneShare);
    int majorAxis = 1;
    int minorAxis = 0;
    float majorAxisWeight = 1.0;
    float minorAxisWeight = 0.0;
    resolveDominantBiplanarAxes(absoluteNormal, majorAxis, minorAxis, majorAxisWeight, minorAxisWeight);

    // Analytical Nyquist attenuation across the 4 spatial octave bands (32 m, 5.33 m, 1.33 m, 0.20 m).
    const float macroBandWeight = evaluateNyquistAttenuationWeight(32.0, isotropicFootprintMeters);
    const float mediumBandWeight = evaluateNyquistAttenuationWeight(5.33, isotropicFootprintMeters);
    const float fineBandWeight = evaluateNyquistAttenuationWeight(1.33, isotropicFootprintMeters);
    const float microBandWeight = evaluateNyquistAttenuationWeight(0.20, isotropicFootprintMeters);

    float4 macroField = float4(0.0, 0.0, 0.0, 0.0);
    if (macroBandWeight > 1.0e-3) {
        macroField = sampleMetricOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 1u, 7u, uint3(131u, 521u, 907u));
    }
    const bool needsConjugateField = parameters.granularClastWeight > 0.14;
    float4 mediumFieldPrimary = float4(0.0, 0.0, 0.0, 0.0);
    float4 mediumFieldConjugate = float4(0.0, 0.0, 0.0, 0.0);
    if (mediumBandWeight > 1.0e-3) {
        mediumFieldPrimary = sampleMetricOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 3u, 6u, uint3(277u, 653u, 1187u));
        if (needsConjugateField) {
            mediumFieldConjugate = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 5u, 7u, uint3(941u, 313u, 1609u));
        }
    }
    float4 fineFieldPrimary = float4(0.0, 0.0, 0.0, 0.0);
    float4 fineFieldConjugate = float4(0.0, 0.0, 0.0, 0.0);
    if (fineBandWeight > 1.0e-3) {
        fineFieldPrimary = sampleMetricOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 3u, 4u, uint3(463u, 829u, 1451u));
        if (needsConjugateField) {
            fineFieldConjugate = sampleMetricOctaveThreeDimensional(
                biasedVoxelCell, voxelFraction, cellsPerMeter, 5u, 5u, uint3(1223u, 619u, 2081u));
        }
    }
    float4 microField = float4(0.0, 0.0, 0.0, 0.0);
    if (microBandWeight > 1.0e-3) {
        microField = sampleMetricOctaveThreeDimensional(
            biasedVoxelCell, voxelFraction, cellsPerMeter, 5u, 2u, uint3(1733u, 977u, 2503u));
    }

    float heightAccumulated = 0.0;
    float3 gradientAccumulated = float3(0.0, 0.0, 0.0);
    float fractureCavitySignal = 0.0;
    float clastCavitySignal = 0.0;
    float facetToneAccumulated = 0.0;

    // 1. Self-similar 4-octave fractal crag & weathered mineral relief (32 m, 5.33 m, 1.33 m, 0.20 m).
    const float macroScale = parameters.macroReliefWeight * macroBandWeight;
    heightAccumulated += macroField.x * (0.32 * macroScale);
    gradientAccumulated += macroField.yzw * (6.20 * macroScale);

    accumulateFractalClastOctave(
        mediumFieldPrimary, mediumFieldConjugate, mediumBandWeight, parameters.mediumReliefWeight * mediumBandWeight,
        parameters.granularClastWeight, 0.26, 1.15, 0.42, heightAccumulated, gradientAccumulated, clastCavitySignal);
    accumulateFractalClastOctave(
        fineFieldPrimary, fineFieldConjugate, fineBandWeight, parameters.fineReliefWeight * fineBandWeight,
        parameters.granularClastWeight, 0.18, 0.26, 0.34, heightAccumulated, gradientAccumulated, clastCavitySignal);

    if (microBandWeight > 1.0e-3) {
        const float microScale = parameters.fineReliefWeight * microBandWeight;
        heightAccumulated += microField.x * (0.10 * microScale);
        gradientAccumulated += microField.yzw * (0.026 * microScale);
        clastCavitySignal += saturate(-microField.x) * microBandWeight * 0.22;
    }

    // 2. Irregular angular polygonal rock cleavage facets & fracture cracks via biplanar Voronoi (Worley 1996).
    const float facetStructureStrength = max(parameters.fractureJointSharpness, parameters.granularClastWeight * 0.65);
    if (facetStructureStrength > 0.08) {
        const float2 warpOffset = float2(macroField.x, mediumFieldPrimary.x) * float2(0.18 * macroBandWeight, 0.08 * mediumBandWeight);
        const float macroVoronoiNyquist = evaluateNyquistAttenuationWeight(9.0, isotropicFootprintMeters);
        const float macroVoronoiWeight = facetStructureStrength * macroVoronoiNyquist;
        if (macroVoronoiWeight > 1.0e-3) {
            const float bevelScale = 0.22 * parameters.fractureJointSharpness + 0.08 * parameters.granularClastWeight;
            const float tiltScale = 0.16 * facetStructureStrength;
            accumulateVoronoiAxisProjection(
                majorAxis, majorAxisWeight * macroVoronoiWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 9.0,
                warpOffset, 401u, 0.085, tiltScale, bevelScale, 0.72, 0.65, heightAccumulated, gradientAccumulated,
                fractureCavitySignal, facetToneAccumulated);
            accumulateVoronoiAxisProjection(
                minorAxis, minorAxisWeight * macroVoronoiWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 9.0,
                warpOffset, 401u, 0.085, tiltScale, bevelScale, 0.72, 0.65, heightAccumulated, gradientAccumulated,
                fractureCavitySignal, facetToneAccumulated);
        }
        const float fineVoronoiNyquist = evaluateNyquistAttenuationWeight(1.8, isotropicFootprintMeters);
        const float fineVoronoiWeight = facetStructureStrength * fineVoronoiNyquist;
        if (fineVoronoiWeight > 1.0e-3) {
            const float bevelScaleFine = 0.18 * parameters.fractureJointSharpness + 0.10 * parameters.granularClastWeight;
            const float tiltScaleFine = 0.14 * facetStructureStrength;
            accumulateVoronoiAxisProjection(
                majorAxis, majorAxisWeight * fineVoronoiWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 1.8,
                warpOffset * 0.65, 1151u, 0.08, tiltScaleFine, bevelScaleFine, 0.62, 0.50, heightAccumulated,
                gradientAccumulated, fractureCavitySignal, facetToneAccumulated);
            accumulateVoronoiAxisProjection(
                minorAxis, minorAxisWeight * fineVoronoiWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 1.8,
                warpOffset * 0.65, 1151u, 0.08, tiltScaleFine, bevelScaleFine, 0.62, 0.50, heightAccumulated,
                gradientAccumulated, fractureCavitySignal, facetToneAccumulated);
        }
    }

    // 3. Warped 3D sedimentary strata ledges (seamless Band A <-> Band B) & anisotropic wind drifts.
    float beddingAlbedoSignal = 0.0;
    float beddingCavitySignal = 0.0;
    accumulateStratigraphicBeddingField(
        parameters.beddingAnisotropy, max(steepWallShare, stratigraphicDipExposure * 0.85), stratigraphicHeightMeters,
        stratigraphicGradientDirectionChart, stratigraphicBandPhase, macroField, macroBandWeight, mediumFieldPrimary,
        mediumBandWeight, stratigraphicFootprintMeters, heightAccumulated, gradientAccumulated, beddingAlbedoSignal,
        beddingCavitySignal);
    accumulateAnisotropicWindDriftField(
        parameters.directionalRippleWeight, horizontalPlaneShare, materialCoordinatesMeters, macroField,
        macroBandWeight, horizontalFootprintMeters, heightAccumulated, gradientAccumulated, clastCavitySignal);

    fractureCavitySignal = max(fractureCavitySignal, vertexFractureProximity * 0.72);
    const float3 scaledChartGradient = gradientAccumulated * parameters.normalReliefAmplitude;

    // 4. Toksvig (2005) sub-pixel normal slope variance folding for zero distant moire or shimmering.
    const float reliefAmplitudeSquared = parameters.normalReliefAmplitude * parameters.normalReliefAmplitude;
    const float unresolvedEnergy =
        (1.0 - macroBandWeight * macroBandWeight) * parameters.macroReliefWeight * 0.06 +
        (1.0 - mediumBandWeight * mediumBandWeight) * parameters.mediumReliefWeight * 0.12 +
        (1.0 - fineBandWeight * fineBandWeight) * parameters.fineReliefWeight * 0.10 +
        (1.0 - microBandWeight * microBandWeight) * parameters.fineReliefWeight * 0.05;
    const float unresolvedNormalVariance = clamp(unresolvedEnergy * reliefAmplitudeSquared, 0.0, 0.34);

    const float combinedCavityMask = saturate(
        fractureCavitySignal * 0.64 + beddingCavitySignal * 0.52 + clastCavitySignal * 0.44 +
        saturate(-heightAccumulated) * 0.30);
    const float resolvedDetailVisibility = saturate(max(macroBandWeight * 0.65, max(mediumBandWeight, fineBandWeight)));
    const float cavityAmbientOcclusion = clamp(
        1.0 - lerp(0.20 * parameters.cavityDarkeningDepth, combinedCavityMask * parameters.cavityDarkeningDepth,
                   resolvedDetailVisibility),
        0.55, 1.0);

    const float sunCosineOverSurface = saturate(dot(surfaceNormalChartUnit, sunDirectionChartUnit));
    const float grazingSunFactor =
        (1.0 - smoothstep(0.08, 0.62, sunCosineOverSurface)) * smoothstep(0.01, 0.08, sunCosineOverSurface);
    const float microOccludedFraction =
        saturate(dot(scaledChartGradient, sunDirectionChartUnit) * 0.45 + saturate(-heightAccumulated) * 0.55 +
                 fractureCavitySignal * 0.55) *
        grazingSunFactor * saturate(parameters.normalReliefAmplitude) * resolvedDetailVisibility;
    const float directHeightMicroShadow = clamp(1.0 - 0.56 * microOccludedFraction, 0.38, 1.0);

    const float mineralSpeckle =
        macroField.x * macroBandWeight * 0.30 + mediumFieldPrimary.x * mediumBandWeight * 0.32 +
        fineFieldPrimary.x * fineBandWeight * 0.22 + microField.x * microBandWeight * 0.16;
    const float albedoGrainSignal =
        clamp(mineralSpeckle + facetToneAccumulated * 0.48 + beddingAlbedoSignal * 0.68 - fractureCavitySignal * 0.28,
              -1.0, 1.0);
    const float roughnessDelta =
        clamp((fractureCavitySignal * 0.40 + beddingCavitySignal * 0.28 - mineralSpeckle * 0.40 -
               facetToneAccumulated * 0.18) * parameters.roughnessVariationAmplitude,
              -0.26, 0.26);

    SurfaceTriplanarMicrostructureSample sample;
    sample.combinedMicroHeight = clamp(heightAccumulated, -1.0, 1.0);
    sample.chartSpaceHeightGradient = scaledChartGradient;
    sample.cavityAmbientOcclusion = cavityAmbientOcclusion;
    sample.directHeightMicroShadow = directHeightMicroShadow;
    sample.albedoGrainSignal = albedoGrainSignal;
    sample.roughnessDelta = roughnessDelta;
    sample.unresolvedNormalVariance = unresolvedNormalVariance;
    sample.snowCrystalSparkle = (eyeDistanceMeters < 60.0 && snowIceCover <= 0.14)
        ? evaluateSnowCrystalSparkleSignal(parameters.crystalSparkleStrength, materialCoordinatesMeters, surfaceGrid,
                                           viewDirectionChartUnit, horizontalFootprintMeters)
        : 0.0;
    return sample;
}
