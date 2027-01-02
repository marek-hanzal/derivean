// Cohesive Operators 5 (GlacialTroughPass, Mode 0), 6 (AeolianTransportPass, Mode 1), 7 (CoastalAbrasionAndDriftPass,
// Mode 2), plus multi-scale coarse->fine bicubic delta upsample (Mode 3) and fine->coarse downsample (Mode 4) (278
// lines): deterministic 16x16 workgroups with 20x20 groupshared elevation+material tiles and per-cell operator weights.

#include "meso-evolution/MesoTransportPhysics.slang"

#ifdef DERIVEAN_DXIL
Sampler2D sourceElevationTexture : register(t0, space0) : register(s0, space0);
Sampler2D sourceSurfaceMaterialTexture : register(t1, space0) : register(s1, space0);
Sampler2D sourceAuxiliaryTexture : register(t2, space0) : register(s2, space0);
Sampler2D referenceElevationTexture : register(t3, space0) : register(s3, space0);
Sampler2D referenceFineMaterialTexture : register(t4, space0) : register(s4, space0);
Sampler2D operatorWeightsATexture : register(t5, space0) : register(s5, space0);
Sampler2D operatorWeightsBTexture : register(t6, space0) : register(s6, space0);
Sampler2D operatorWeightsCTexture : register(t7, space0) : register(s7, space0);
WTexture2D<float> destinationElevationTexture : register(u0, space1);
WTexture2D<float4> destinationSurfaceMaterialTexture : register(u1, space1);
ConstantBuffer<MesoTransportOperatorUniforms> transportUniforms : register(b0, space2);
#else
ConstantBuffer<MesoTransportOperatorUniforms> transportUniforms;
Sampler2D sourceElevationTexture;
Sampler2D sourceSurfaceMaterialTexture;
Sampler2D sourceAuxiliaryTexture;
Sampler2D referenceElevationTexture;
Sampler2D referenceFineMaterialTexture;
Sampler2D operatorWeightsATexture;
Sampler2D operatorWeightsBTexture;
Sampler2D operatorWeightsCTexture;
WTexture2D<float> destinationElevationTexture;
WTexture2D<float4> destinationSurfaceMaterialTexture;
#endif

groupshared float tileTransportElevation[400];
groupshared float tileTransportSandMeters[400];

static const int2 transportNeighborOffsets[8] = {
    int2(-1, -1), int2(0, -1), int2(1, -1), int2(-1, 0),
    int2(1, 0),   int2(-1, 1), int2(0, 1),  int2(1, 1),
};
static const float transportNeighborDistances[8] = {
    1.41421356, 1.0, 1.41421356, 1.0, 1.0, 1.41421356, 1.0, 1.41421356,
};

uint resolveTransportTileIndex(int tileX, int tileY) { return uint(tileY * 20 + tileX); }

void executeTransportDownsample(uint2 pixelCoordinate, uint gridDimension) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const int2 baseFineTexel = int2(pixelCoordinate) * 4;
    float elevationSum = 0.0;
    float4 materialSum = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (int offsetY = 0; offsetY < 4; ++offsetY) {
        [unroll]
        for (int offsetX = 0; offsetX < 4; ++offsetX) {
            const int2 probe = baseFineTexel + int2(offsetX, offsetY);
            elevationSum += sampleGridTexelNearest(sourceElevationTexture, probe, mesoEvolutionFineDimension).x;
            materialSum += sampleGridTexelNearest(sourceSurfaceMaterialTexture, probe, mesoEvolutionFineDimension);
        }
    }
    destinationElevationTexture.Store(pixelCoordinate, elevationSum * (1.0 / 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, materialSum * (1.0 / 16.0));
}

void executeTransportUpsample(uint2 pixelCoordinate, uint gridDimension) {
    if (pixelCoordinate.x >= gridDimension || pixelCoordinate.y >= gridDimension) {
        return;
    }
    const float inverseSpan = 1.0 / max(float(gridDimension - 1u), 1.0);
    const float2 normalizedCoordinates = float2(pixelCoordinate) * inverseSpan;
    const int2 fineTexel = int2(pixelCoordinate);
    const float baseFineElevation = sampleGridTexelNearest(sourceAuxiliaryTexture, fineTexel, gridDimension).x;
    const float4 baseFineMaterial = sampleGridTexelNearest(referenceFineMaterialTexture, fineTexel, gridDimension);
    const float coarseDeltaMeters = sampleCoarseElevationDeltaCubic(
        sourceElevationTexture, referenceElevationTexture, normalizedCoordinates);
    const float4 coarseMaterial =
        sampleGridBilinear(sourceSurfaceMaterialTexture, normalizedCoordinates, mesoEvolutionCoarseDimension);
    const float edgeGuard = computeGridEdgeFade(pixelCoordinate, gridDimension, 0.475, 0.498);

    destinationElevationTexture.Store(pixelCoordinate, max(baseFineElevation + coarseDeltaMeters * edgeGuard, 16.0));
    // Preserve crisp 2048x2048 bedrockHardness in .x while blending transported sand/alluvium/talus smoothly.
    destinationSurfaceMaterialTexture.Store(
        pixelCoordinate,
        float4(baseFineMaterial.x, max(lerp(baseFineMaterial.y, coarseMaterial.y, edgeGuard), 0.0),
               max(lerp(baseFineMaterial.z, coarseMaterial.z, edgeGuard), 0.0),
               max(lerp(baseFineMaterial.w, coarseMaterial.w, edgeGuard), 0.0)));
}

void evaluateAeolianSaltationAndSlipFaceStep(int centerX, int centerY, int2 centerTexel, uint gridDimension,
                                             float centerElevation, float4 centerMaterial, float2 gradientEastSouth,
                                             float effectiveOperatorWeight, float megaduneFactor, float edgeBorderFade,
                                             out float nextElevationOut, out float4 nextMaterialOut) {
    const float cellSpacingMeters = transportUniforms.cellSpacingDomainAndWeights.x;
    const float operatorWeight = effectiveOperatorWeight;
    const bool isFineLevel = (transportUniforms.cellSpacingDomainAndWeights.w > 0.5);
    const float2 rawWind = transportUniforms.aeolianWindAndSupply.xy;
    const float2 windUnit = rawWind / max(length(rawWind), 1.0e-4);
    const float saltationRate = transportUniforms.aeolianWindAndSupply.w * (1.0 + 0.35 * saturate(megaduneFactor));
    const float slipFaceSlopeTangent = max(transportUniforms.aeolianDuneAndSlipFace.y, 0.40);
    const float waterSurfaceElevationMeters = transportUniforms.aeolianDuneAndSlipFace.w;

    const float currentSandMeters = max(centerMaterial.y, 0.0);
    const float bedrockElevationMeters = centerElevation - currentSandMeters;
    const float dryLandGate =
        (waterSurfaceElevationMeters > 1.0)
            ? smoothstep(waterSurfaceElevationMeters + 0.8, waterSurfaceElevationMeters + 4.5, centerElevation)
            : 1.0;

    // 1. Directional wind saltation advection + aerodynamic shadow-zone brink deposition (Werner 1995; Kroy 2002).
    const float windwardSlope = dot(gradientEastSouth, windUnit);
    const float centerShadow = evaluateAeolianWindShadow(
        sourceElevationTexture, centerTexel, gridDimension, centerElevation, windUnit, cellSpacingMeters);
    const int2 upwindTexel = centerTexel - int2(round(windUnit * (isFineLevel ? 2.0 : 1.0)));
    const float upwindElevation = sampleGridTexelNearest(sourceElevationTexture, upwindTexel, gridDimension).x;
    const float upwindSandMeters = max(sampleGridTexelNearest(sourceSurfaceMaterialTexture, upwindTexel, gridDimension).y, 0.0);
    const float upwindShadow = evaluateAeolianWindShadow(
        sourceElevationTexture, upwindTexel, gridDimension, upwindElevation, windUnit, cellSpacingMeters);

    // Wind erodes unshadowed windward stoss faces and deposits sharply as soon as flow separates past the dune brink.
    const float stossErosionPotential =
        max(0.28 + 1.85 * max(windwardSlope, 0.0), 0.0) * (1.0 - centerShadow) * smoothstep(0.15, 2.5, currentSandMeters);
    const float incomingSaltationFlux =
        (1.0 - upwindShadow) * smoothstep(0.15, 2.5, upwindSandMeters) * (0.28 + 1.65 * max((centerElevation - upwindElevation) / max(cellSpacingMeters, 1.0), 0.0));
    const float leeDepositionCapture = smoothstep(0.15, 0.72, centerShadow) + smoothstep(0.05, 0.35, -windwardSlope) * 0.65;

    const float transportScale = (isFineLevel ? 0.065 : 0.28) * saltationRate * operatorWeight * dryLandGate;
    const float saltationSandDelta =
        (incomingSaltationFlux * (0.52 + 0.72 * leeDepositionCapture) - stossErosionPotential * 0.56) * transportScale;

    // 2. Exact granular angle-of-repose avalanche on sand slip-faces (~31-32 deg) — smooth wind-drifted single brink!
    float avalancheDeltaMeters = 0.0;
    [unroll]
    for (uint directionIndex = 0u; directionIndex < 8u; ++directionIndex) {
        const int2 offset = transportNeighborOffsets[directionIndex];
        const uint neighborShared = resolveTransportTileIndex(centerX + offset.x, centerY + offset.y);
        const float neighborElevation = tileTransportElevation[neighborShared];
        const float neighborSandMeters = tileTransportSandMeters[neighborShared];
        const float neighborDistance = cellSpacingMeters * transportNeighborDistances[directionIndex];
        const float heightDifference = centerElevation - neighborElevation;
        const float excessMeters = abs(heightDifference) - slipFaceSlopeTangent * neighborDistance;
        if (excessMeters > 0.0) {
            const float directionalWeight = (offset.x != 0 && offset.y != 0) ? 0.70710678 : 1.0;
            const float transferAvailability =
                (heightDifference > 0.0) ? smoothstep(0.1, 1.4, currentSandMeters)
                                         : smoothstep(0.1, 1.4, neighborSandMeters);
            avalancheDeltaMeters += (heightDifference > 0.0 ? -1.0 : 1.0) * excessMeters * 0.16 * directionalWeight *
                                    transferAvailability;
        }
    }

    const float sandDeltaMeters =
        clamp((saltationSandDelta + avalancheDeltaMeters * operatorWeight * dryLandGate) * edgeBorderFade,
              -currentSandMeters, 4.5);
    const float nextSandMeters = clamp(currentSandMeters + sandDeltaMeters, 0.0, 140.0);

    // Subtle wind-aligned abrasion on exposed upwind bedrock outcrops (zero effect under sand cover).
    const float exposedRockMask = (1.0 - smoothstep(0.2, 2.0, nextSandMeters)) * smoothstep(0.55, 0.85, centerMaterial.x);
    const float bedrockDeflation =
        -exposedRockMask * (1.0 - centerShadow) * max(windwardSlope, 0.0) * 0.12 * saltationRate * operatorWeight *
        (isFineLevel ? 0.15 : 1.0) * dryLandGate * edgeBorderFade;

    nextElevationOut = max(bedrockElevationMeters + bedrockDeflation + nextSandMeters, 16.0);
    nextMaterialOut = float4(centerMaterial.x, nextSandMeters, centerMaterial.z, centerMaterial.w);
}

[numthreads(16, 16, 1)]
[shader("compute")]
void computeMain(uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
                 uint3 groupThreadIdentifier : SV_GroupThreadID,
                 uint3 groupIdentifier : SV_GroupID) {
    const uint passMode = transportUniforms.passModeDimensionIterationAndSeed.x;
    const uint gridDimension = transportUniforms.passModeDimensionIterationAndSeed.y;

    if (passMode == 4u) {
        executeTransportDownsample(dispatchThreadIdentifier.xy, gridDimension);
        return;
    }
    if (passMode == 3u) {
        executeTransportUpsample(dispatchThreadIdentifier.xy, gridDimension);
        return;
    }

    const uint linearLocalIndex = groupThreadIdentifier.y * 16u + groupThreadIdentifier.x;
    const int2 groupOriginTexel = int2(groupIdentifier.xy) * 16;
    [loop]
    for (uint loadIndex = linearLocalIndex; loadIndex < 400u; loadIndex += 256u) {
        const int2 globalTexel = groupOriginTexel + int2(int(loadIndex % 20u) - 2, int(loadIndex / 20u) - 2);
        tileTransportElevation[loadIndex] = sampleGridTexelNearest(sourceElevationTexture, globalTexel, gridDimension).x;
        tileTransportSandMeters[loadIndex] =
            max(sampleGridTexelNearest(sourceSurfaceMaterialTexture, globalTexel, gridDimension).y, 0.0);
    }
    GroupMemoryBarrierWithGroupSync();

    if (dispatchThreadIdentifier.x >= gridDimension || dispatchThreadIdentifier.y >= gridDimension) {
        return;
    }

    const int centerX = int(groupThreadIdentifier.x) + 2;
    const int centerY = int(groupThreadIdentifier.y) + 2;
    const uint centerShared = resolveTransportTileIndex(centerX, centerY);
    const int2 centerTexel = int2(dispatchThreadIdentifier.xy);
    const float cellSpacingMeters = transportUniforms.cellSpacingDomainAndWeights.x;
    const float centerElevation = tileTransportElevation[centerShared];
    const float4 centerMaterial = sampleGridTexelNearest(sourceSurfaceMaterialTexture, centerTexel, gridDimension);

    const float eastElevation = tileTransportElevation[resolveTransportTileIndex(centerX + 1, centerY)];
    const float westElevation = tileTransportElevation[resolveTransportTileIndex(centerX - 1, centerY)];
    const float southElevation = tileTransportElevation[resolveTransportTileIndex(centerX, centerY + 1)];
    const float northElevation = tileTransportElevation[resolveTransportTileIndex(centerX, centerY - 1)];
    const float2 gradientEastSouth =
        float2(eastElevation - westElevation, southElevation - northElevation) / max(2.0 * cellSpacingMeters, 1.0);
    const float localSlopeMagnitude = length(gradientEastSouth);
    const float averageNeighborElevation = 0.25 * (eastElevation + westElevation + southElevation + northElevation);
    const float localConcavityNormalized =
        (averageNeighborElevation - centerElevation) / max(cellSpacingMeters, 1.0);
    const float edgeBorderFade = computeGridEdgeFade(dispatchThreadIdentifier.xy, gridDimension, 0.468, 0.496);
    const float domainSpanMeters = transportUniforms.cellSpacingDomainAndWeights.y;
    const bool isPlanetarySeed = (transportUniforms.worldOriginAndPlanetaryFlags.z > 0.5);
    const bool usePerCellWeightMaps =
        isPlanetarySeed && (transportUniforms.planetaryTransportModulators.x > 0.5);
    const float2 operatorWeightsCoordinate =
        computeOperatorWeightsTextureCoordinate(dispatchThreadIdentifier.xy, gridDimension, domainSpanMeters);
    const float4 operatorWeightsA =
        usePerCellWeightMaps ? operatorWeightsATexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsB =
        usePerCellWeightMaps ? operatorWeightsBTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(1.0, 1.0, 1.0, 1.0);
    const float4 operatorWeightsC =
        usePerCellWeightMaps ? operatorWeightsCTexture.SampleLevel(operatorWeightsCoordinate, 0.0)
                             : float4(0.0, 0.0, 0.0, 0.0);
    const float uniformOperatorWeight = transportUniforms.cellSpacingDomainAndWeights.z;

    if (passMode == 0u) {
        const float effectiveGlacialWeight =
            resolveEffectivePlanetaryOperatorWeight(uniformOperatorWeight, operatorWeightsA.z, usePerCellWeightMaps);
        float glacialDeltaMeters = 0.0;
        float glacialTalusDelta = 0.0;
        evaluateGlacialTroughStep(centerElevation, centerMaterial.x, localSlopeMagnitude, localConcavityNormalized,
                                  averageNeighborElevation, effectiveGlacialWeight, usePerCellWeightMaps,
                                  transportUniforms, edgeBorderFade, glacialDeltaMeters, glacialTalusDelta);
        destinationElevationTexture.Store(dispatchThreadIdentifier.xy, max(centerElevation + glacialDeltaMeters, 8.0));
        destinationSurfaceMaterialTexture.Store(
            dispatchThreadIdentifier.xy,
            float4(centerMaterial.x, centerMaterial.y, centerMaterial.z,
                   min(centerMaterial.w + glacialTalusDelta, 128.0)));
        return;
    }

    if (passMode == 1u) {
        const float effectiveAeolianWeight =
            resolveEffectivePlanetaryOperatorWeight(uniformOperatorWeight, operatorWeightsA.w, usePerCellWeightMaps);
        const float megaduneFactor =
            usePerCellWeightMaps ? smoothstep(0.35, 0.85, operatorWeightsA.w)
                                 : (isPlanetarySeed ? transportUniforms.planetaryTransportModulators.w : 0.0);
        float nextElevationMeters = centerElevation;
        float4 nextMaterial = centerMaterial;
        evaluateAeolianSaltationAndSlipFaceStep(centerX, centerY, centerTexel, gridDimension, centerElevation,
                                                centerMaterial, gradientEastSouth, effectiveAeolianWeight,
                                                megaduneFactor, edgeBorderFade, nextElevationMeters, nextMaterial);
        destinationElevationTexture.Store(dispatchThreadIdentifier.xy, nextElevationMeters);
        destinationSurfaceMaterialTexture.Store(dispatchThreadIdentifier.xy, nextMaterial);
        return;
    }

    const float effectiveCoastalWeight =
        resolveEffectivePlanetaryOperatorWeight(uniformOperatorWeight, operatorWeightsB.x, usePerCellWeightMaps) *
        (usePerCellWeightMaps ? (1.0 + 0.12 * operatorWeightsC.z) : 1.0);
    float nextElevationMeters = centerElevation;
    float4 nextMaterial = centerMaterial;
    evaluateCoastalAbrasionAndDriftStep(sourceElevationTexture, sourceSurfaceMaterialTexture, centerTexel, gridDimension,
                                        centerElevation, centerMaterial, gradientEastSouth, localSlopeMagnitude,
                                        averageNeighborElevation, effectiveCoastalWeight, isPlanetarySeed,
                                        transportUniforms, edgeBorderFade, nextElevationMeters, nextMaterial);
    destinationElevationTexture.Store(dispatchThreadIdentifier.xy, nextElevationMeters);
    destinationSurfaceMaterialTexture.Store(dispatchThreadIdentifier.xy, nextMaterial);
}
