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
    float clastCavitySignal = 0.0;

    // 1. Calm multi-octave 3D fBm mineral & terrain grain (32 m, 5.33 m, 1.33 m, 0.20 m; zero Voronoi ink cracks).
    const float macroScale = parameters.macroReliefWeight * macroBandWeight;
    heightAccumulated += macroField.x * (0.28 * macroScale);
    gradientAccumulated += macroField.yzw * (4.40 * macroScale);

    accumulateFractalClastOctave(
        mediumFieldPrimary, mediumFieldConjugate, mediumBandWeight, parameters.mediumReliefWeight * mediumBandWeight,
        parameters.granularClastWeight, 0.22, 0.90, 0.28, heightAccumulated, gradientAccumulated, clastCavitySignal);
    accumulateFractalClastOctave(
        fineFieldPrimary, fineFieldConjugate, fineBandWeight, parameters.fineReliefWeight * fineBandWeight,
        parameters.granularClastWeight, 0.14, 0.20, 0.22, heightAccumulated, gradientAccumulated, clastCavitySignal);

    if (microBandWeight > 1.0e-3) {
        const float microScale = parameters.fineReliefWeight * microBandWeight;
        heightAccumulated += microField.x * (0.08 * microScale);
        gradientAccumulated += microField.yzw * (0.020 * microScale);
        clastCavitySignal += saturate(-microField.x) * microBandWeight * 0.14;
    }

    // 2. Ink-free biplanar angular rock cleavage facets (pure sunlit facet normal tilts, zero black crack borders).
    float facetToneAccumulated = 0.0;
    float fractureCavitySignal = vertexFractureProximity * 0.25;
    if (parameters.fractureJointSharpness > 0.04) {
        int majorAxis = 1;
        int minorAxis = 0;
        float majorWeight = 1.0;
        float minorWeight = 0.0;
        resolveDominantBiplanarAxes(absoluteNormal, majorAxis, minorAxis, majorWeight, minorWeight);
        const float cleavageGate = parameters.fractureJointSharpness * (0.04 + 0.96 * steepWallShare);
        const float macroFacetWeight = evaluateNyquistAttenuationWeight(2.4, isotropicFootprintMeters) * cleavageGate;
        const float subFacetWeight = evaluateNyquistAttenuationWeight(0.68, isotropicFootprintMeters) * cleavageGate;
        const float2 macroWarp =
            float2(macroField.x * macroBandWeight, mediumFieldPrimary.x * mediumBandWeight) * 0.24;
        if (macroFacetWeight > 1.0e-3) {
            accumulateVoronoiAxisProjection(
                majorAxis, majorWeight * macroFacetWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 2.6,
                macroWarp, 701u, 0.08, 1.55, 0.30, 0.20, heightAccumulated, gradientAccumulated, facetToneAccumulated);
            accumulateVoronoiAxisProjection(
                minorAxis, minorWeight * macroFacetWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 2.6,
                macroWarp, 701u, 0.08, 1.55, 0.30, 0.20, heightAccumulated, gradientAccumulated, facetToneAccumulated);
        }
        if (subFacetWeight > 1.0e-3) {
            const float2 subWarp =
                float2(mediumFieldPrimary.x * mediumBandWeight, fineFieldPrimary.x * fineBandWeight) * 0.18;
            accumulateVoronoiAxisProjection(
                majorAxis, majorWeight * subFacetWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 0.85,
                subWarp, 1307u, 0.07, 0.55, 0.12, 0.10, heightAccumulated, gradientAccumulated, facetToneAccumulated);
            accumulateVoronoiAxisProjection(
                minorAxis, minorWeight * subFacetWeight, biasedVoxelCell, voxelFraction, cellsPerMeter, 0.85,
                subWarp, 1307u, 0.07, 0.55, 0.12, 0.10, heightAccumulated, gradientAccumulated, facetToneAccumulated);
        }
    }

    // 3. Soft warped 3D sedimentary bedding (seamless Band A <-> Band B) & anisotropic wind drifts.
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

    const float3 scaledChartGradient = gradientAccumulated * parameters.normalReliefAmplitude;

    // 3. Toksvig (2005) sub-pixel normal slope variance folding for zero distant moire or shimmering.
    const float reliefAmplitudeSquared = parameters.normalReliefAmplitude * parameters.normalReliefAmplitude;
    const float unresolvedEnergy =
        (1.0 - macroBandWeight * macroBandWeight) * parameters.macroReliefWeight * 0.05 +
        (1.0 - mediumBandWeight * mediumBandWeight) * parameters.mediumReliefWeight * 0.10 +
        (1.0 - fineBandWeight * fineBandWeight) * parameters.fineReliefWeight * 0.08 +
        (1.0 - microBandWeight * microBandWeight) * parameters.fineReliefWeight * 0.04;
    const float unresolvedNormalVariance = clamp(unresolvedEnergy * reliefAmplitudeSquared, 0.0, 0.24);

    const float combinedCavityMask = saturate(
        fractureCavitySignal * 0.35 + beddingCavitySignal * 0.30 + clastCavitySignal * 0.32 +
        saturate(-heightAccumulated) * 0.22);
    const float resolvedDetailVisibility = saturate(max(macroBandWeight * 0.65, max(mediumBandWeight, fineBandWeight)));
    const float cavityAmbientOcclusion = clamp(
        1.0 - lerp(0.14 * parameters.cavityDarkeningDepth, combinedCavityMask * parameters.cavityDarkeningDepth,
                   resolvedDetailVisibility),
        0.86, 1.0);

    const float sunCosineOverSurface = saturate(dot(surfaceNormalChartUnit, sunDirectionChartUnit));
    const float grazingSunFactor =
        (1.0 - smoothstep(0.08, 0.62, sunCosineOverSurface)) * smoothstep(0.01, 0.08, sunCosineOverSurface);
    const float microOccludedFraction =
        saturate(dot(scaledChartGradient, sunDirectionChartUnit) * 0.35 + saturate(-heightAccumulated) * 0.35 +
                 fractureCavitySignal * 0.25) *
        grazingSunFactor * saturate(parameters.normalReliefAmplitude) * resolvedDetailVisibility;
    const float directHeightMicroShadow = clamp(1.0 - 0.22 * microOccludedFraction, 0.85, 1.0);

    const float mineralSpeckle =
        macroField.x * macroBandWeight * 0.32 + mediumFieldPrimary.x * mediumBandWeight * 0.32 +
        fineFieldPrimary.x * fineBandWeight * 0.22 + microField.x * microBandWeight * 0.14;
    const float albedoGrainSignal =
        clamp(mineralSpeckle + beddingAlbedoSignal * 0.55 + facetToneAccumulated * 0.25, -1.0, 1.0);
    const float roughnessDelta =
        clamp((beddingCavitySignal * 0.20 - mineralSpeckle * 0.35) * parameters.roughnessVariationAmplitude,
              -0.16, 0.16);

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
