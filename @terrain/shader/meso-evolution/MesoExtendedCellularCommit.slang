// Cohesive cellular flow/debris commit and world-locked planetary landslide nucleation owner for
// MesoExtendedOperators.comp.slang (312 lines; strictly physical-geometric mechanisms, zero abbreviations).
#pragma once

#include "meso-evolution/MesoExtendedOperatorStages.slang"

static const int2 extendedNeighborOffsets[8] = {
    int2(-1, -1), int2(0, -1), int2(1, -1), int2(-1, 0),
    int2(1, 0),   int2(-1, 1), int2(0, 1),  int2(1, 1),
};
static const float extendedNeighborDistances[8] = {
    1.41421356, 1.0, 1.41421356, 1.0, 1.0, 1.41421356, 1.0, 1.41421356,
};
static const float extendedContourWeights[8] = {
    0.35355339, 0.5, 0.35355339, 0.5, 0.5, 0.35355339, 0.5, 0.35355339,
};

uint resolveExtendedTileIndex(int tileX, int tileY) { return uint(tileY * 20 + tileX); }
uint resolveExtendedInnerIndex(int tileX, int tileY) { return uint((tileY - 1) * 18 + (tileX - 1)); }

float evaluateCellularFlowWeight(uint directionIndex, float headDropMeters, float flowTemperature,
                                 float activeYieldMeters, float cellSpacingMeters, out float excessDropOut) {
    const float neighborDistanceMeters = cellSpacingMeters * extendedNeighborDistances[directionIndex];
    excessDropOut = headDropMeters - evaluateBinghamYieldBarrierMeters(flowTemperature, activeYieldMeters,
                                                                       neighborDistanceMeters, cellSpacingMeters);
    if (excessDropOut <= 1.0e-4) {
        return 0.0;
    }
    return extendedContourWeights[directionIndex] *
           evaluateSafeMesoNonNegativePower(max(excessDropOut / neighborDistanceMeters, 1.0e-5), 1.55);
}

void executeKarstModeAndCommit(uint2 pixelCoordinate, float2 domainHorizontalMeters, float centerElevation,
                               float4 centerMaterial, float4 centerExtended, float4 centerTransient,
                               float2 gradientEastSouth, float localSlopeMagnitude, float averageNeighborElevation,
                               float effectiveOperatorWeight, float edgeBorderFade, bool isFineLevel,
                               MesoExtendedOperatorUniforms uniforms, WTexture2D<float> destinationElevationTexture,
                               WTexture2D<float4> destinationSurfaceMaterialTexture,
                               WTexture2D<float4> destinationExtendedStateTexture,
                               WTexture2D<float4> destinationTransientFlowTexture) {
    float nextElevationMeters = centerElevation;
    float4 nextMaterial = centerMaterial;
    float4 nextExtended = centerExtended;
    evaluateKarstDissolutionStep(domainHorizontalMeters, centerElevation, centerMaterial, centerExtended,
                                 gradientEastSouth, localSlopeMagnitude, averageNeighborElevation,
                                 effectiveOperatorWeight, edgeBorderFade, isFineLevel, uniforms, nextElevationMeters,
                                 nextMaterial, nextExtended);
    destinationElevationTexture.Store(pixelCoordinate, nextElevationMeters);
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, nextMaterial);
    destinationExtendedStateTexture.Store(pixelCoordinate, nextExtended);
    if (!isFineLevel) {
        destinationTransientFlowTexture.Store(pixelCoordinate, centerTransient);
    }
}

int2 resolveLandslideSectorCandidateTexel(uint linearLocalIndex) {
    const uint sectorIndex = linearLocalIndex / 64u;
    const uint candidateInSector = linearLocalIndex % 64u;
    const int2 sectorOriginTexel =
        (sectorIndex == 0u) ? int2(320, 128) : ((sectorIndex == 1u) ? int2(332, 272) : int2(104, 296));
    const int2 sectorSpanTexel =
        (sectorIndex == 0u) ? int2(112, 160) : ((sectorIndex == 1u) ? int2(112, 144) : int2(144, 136));
    return sectorOriginTexel + int2(int(candidateInSector % 8u) * (sectorSpanTexel.x / 8),
                                    int(candidateInSector / 8u) * (sectorSpanTexel.y / 8));
}

void commitCellularEffusiveStep(WTexture2D<float> destinationElevationTexture,
                                WTexture2D<float4> destinationSurfaceMaterialTexture,
                                WTexture2D<float4> destinationExtendedStateTexture,
                                WTexture2D<float4> destinationTransientFlowTexture, uint2 pixelCoordinate,
                                float2 domainHorizontalMeters, float baselineCoarseElevation, float4 centerMaterial,
                                float4 centerExtended, float4 centerTransient, float remainingDepth,
                                float incomingDepth, float incomingHeat, float centerTemperature,
                                float effectiveOperatorWeight, float edgeBorderFade, bool isFinalCoarseStep,
                                MesoExtendedOperatorUniforms uniforms) {
    const float operatorWeight = effectiveOperatorWeight;
    float injectedDepth = 0.0;
    float unusedRampart = 0.0;
    evaluateFissureSourceInjection(domainHorizontalMeters, uniforms, injectedDepth, unusedRampart);
    const float fadedRemainingDepth = max(remainingDepth, 0.0) * edgeBorderFade;
    const float fadedIncomingDepth = max(incomingDepth, 0.0) * edgeBorderFade;
    const float effectiveInjectedDepth = max(injectedDepth, 0.0) * operatorWeight * edgeBorderFade;
    const float nextMobileDepth = fadedRemainingDepth + fadedIncomingDepth + effectiveInjectedDepth;
    const float advectedTemperature =
        (fadedRemainingDepth * centerTemperature + incomingHeat * edgeBorderFade + effectiveInjectedDepth) /
        max(nextMobileDepth, 1.0e-4);
    // Thick central effusive streams stay hot and mobile down 3..4.5 km valleys; thin margins cool faster into levees!
    const float coolingStep =
        uniforms.effusiveRheologyAndCooling.z * (0.08 + 0.95 / (1.0 + nextMobileDepth * 0.65));
    const float nextTemperature = saturate(advectedTemperature - coolingStep);
    const float freezeFraction = isFinalCoarseStep ? 1.0 : ((1.0 - smoothstep(0.06, 0.34, nextTemperature)) * 0.06);
    const float frozenDepth = nextMobileDepth * freezeFraction;
    const float totalSolidifiedMeters = min(centerTransient.z + frozenDepth, 110.0);
    destinationElevationTexture.Store(pixelCoordinate, max(baselineCoarseElevation + totalSolidifiedMeters, 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, centerMaterial);
    destinationExtendedStateTexture.Store(
        pixelCoordinate, float4(totalSolidifiedMeters, centerExtended.y, centerExtended.z, centerExtended.w));
    destinationTransientFlowTexture.Store(
        pixelCoordinate, float4(max(nextMobileDepth - frozenDepth, 0.0), nextTemperature, totalSolidifiedMeters,
                                max(centerTransient.w * 0.96, saturate(incomingDepth * 0.65) * nextTemperature)));
}

void commitCellularMassWastingStep(WTexture2D<float> destinationElevationTexture,
                                   WTexture2D<float4> destinationSurfaceMaterialTexture,
                                   WTexture2D<float4> destinationExtendedStateTexture,
                                   WTexture2D<float4> destinationTransientFlowTexture, uint2 pixelCoordinate,
                                   float centerElevation, float baselineCoarseElevation, float4 centerMaterial,
                                   float4 centerExtended, float4 centerTransient, float remainingDepth,
                                   float incomingDepth, float2 incomingMomentum, float localSlopeMagnitude,
                                   float edgeBorderFade, bool isFinalCoarseStep) {
    const float nextMobileDepth = max(remainingDepth + incomingDepth, 0.0) * edgeBorderFade;
    // Sweep excavated headscarp chute clean so conserved mass fans boldly out across the valley/gorge floor as a thick
    // hummocky rockslide dam lobe!
    const float outsideScarGate = 1.0 - smoothstep(1.0, 6.0, centerTransient.x);
    const float settleFraction =
        isFinalCoarseStep ? 1.0 : ((1.0 - smoothstep(0.12, 0.34, localSlopeMagnitude)) * 0.24 * outsideScarGate);
    const float settledDepth = nextMobileDepth * settleFraction;
    const float2 previousDirection = centerTransient.zw;
    const float2 blendedDirection = previousDirection * 0.82 + incomingMomentum * 0.45;
    const float blendedLength = length(blendedDirection);
    const float2 unitDirection = (blendedLength > 1.0e-4) ? (blendedDirection / blendedLength) : previousDirection;
    const float finalDepositedMeters =
        max(centerElevation + settledDepth - baselineCoarseElevation + centerTransient.x, 0.0);
    destinationElevationTexture.Store(pixelCoordinate, max(centerElevation + settledDepth, 16.0));
    destinationSurfaceMaterialTexture.Store(
        pixelCoordinate,
        float4(centerMaterial.x, centerMaterial.y, centerMaterial.z, min(centerMaterial.w + settledDepth * 0.65, 128.0)));
    destinationExtendedStateTexture.Store(
        pixelCoordinate, float4(centerExtended.x, centerExtended.y, centerExtended.z,
                                min(centerExtended.w + settledDepth + centerTransient.x * 0.04, 160.0)));
    destinationTransientFlowTexture.Store(
        pixelCoordinate,
        float4(centerTransient.x, isFinalCoarseStep ? finalDepositedMeters : max(nextMobileDepth - settledDepth, 0.0),
               unitDirection.x, unitDirection.y));
}

void evaluateLandslideSectorExcavation(uint2 pixelCoordinate, uint gridDimension, float centerElevation,
                                       float4 centerMaterial, float4 centerExtended, float4 sectorWinnerFirst,
                                       float4 sectorWinnerSecond, float4 sectorWinnerThird,
                                       MesoExtendedOperatorUniforms uniforms,
                                       WTexture2D<float> destinationElevationTexture,
                                       WTexture2D<float4> destinationSurfaceMaterialTexture,
                                       WTexture2D<float4> destinationExtendedStateTexture,
                                       WTexture2D<float4> destinationTransientFlowTexture) {
    const float domainSpanMeters = uniforms.cellSpacingDomainWeightAndFlags.y;
    const float2 domainHorizontalMeters = texelCoordinateToWorldHorizontal(
        pixelCoordinate, gridDimension, domainSpanMeters, uniforms.worldOriginAndPlanetaryFlags.xy);
    const float headscarpDropMeters = uniforms.landslideThresholdsAndRunout.y;
    const float operatorWeight = uniforms.cellSpacingDomainWeightAndFlags.z;
    const uint triggerSeed = uniforms.passModeDimensionIterationAndSeed.w ^ uniforms.landslideSeedAndCounts.x;
    const float edgeBorderFade = computeGridEdgeFade(pixelCoordinate, gridDimension, 0.46, 0.495);

    const float4 sectorWinners[3] = {sectorWinnerFirst, sectorWinnerSecond, sectorWinnerThird};
    const float maximumSectorScore = max(sectorWinnerFirst.x, max(sectorWinnerSecond.x, sectorWinnerThird.x));
    const float headscarpExtentScale = clamp(headscarpDropMeters / 168.0, 0.56, 1.18);
    float totalExcavatedMeters = 0.0;
    float2 selectedRunoutDirection = float2(0.0, 0.0);
    [unroll]
    for (uint sectorIndex = 0u; sectorIndex < 3u; ++sectorIndex) {
        const float4 winner = sectorWinners[sectorIndex];
        if (winner.x <= 0.15 || winner.x < maximumSectorScore * 0.96) {
            continue;
        }
        const bool isPrimaryWinner = (winner.x >= maximumSectorScore - 1.0e-4);
        const float2 scarCenterMeters = texelCoordinateToWorldHorizontal(
            uint2(uint(winner.y), uint(winner.z)), gridDimension, domainSpanMeters,
            uniforms.worldOriginAndPlanetaryFlags.xy);
        const float2 downslopeUnit = float2(cos(winner.w), sin(winner.w));
        const float scaleMultiplier = (isPrimaryWinner ? 1.0 : 0.72) * headscarpExtentScale;
        const float carvedMeters = evaluateArcuateHeadscarpCarveMeters(
            domainHorizontalMeters, scarCenterMeters, downslopeUnit, headscarpDropMeters * (isPrimaryWinner ? 1.0 : 0.72),
            1220.0 * scaleMultiplier, 680.0 * scaleMultiplier, triggerSeed + sectorIndex * 7919u);
        if (carvedMeters > totalExcavatedMeters) {
            totalExcavatedMeters = carvedMeters;
            selectedRunoutDirection = downslopeUnit;
        }
    }
    const float clampedCarvedMeters =
        min(totalExcavatedMeters * operatorWeight * edgeBorderFade, max(centerElevation - 24.0, 0.0));
    destinationElevationTexture.Store(pixelCoordinate, max(centerElevation - clampedCarvedMeters, 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, centerMaterial);
    destinationExtendedStateTexture.Store(pixelCoordinate, centerExtended);
    destinationTransientFlowTexture.Store(
        pixelCoordinate,
        float4(clampedCarvedMeters, clampedCarvedMeters, selectedRunoutDirection.x, selectedRunoutDirection.y));
}

// Evaluates one world-locked planetary 2,800 m landslide cell candidate ONCE per workgroup into cache outputs.
bool evaluatePlanetaryWorldLockedLandslideCellCandidate(
    Sampler2D sourceElevationTexture, Sampler2D sourceSurfaceMaterialTexture, Sampler2D operatorWeightsBTexture,
    Sampler2D operatorWeightsCTexture, int2 worldCell, uint gridDimension, MesoExtendedOperatorUniforms uniforms,
    out float2 candidateWorldMetersOut, out float2 downslopeUnitOut) {
    static const float landslideWorldCellSpanMeters = 2800.0;
    const float cellSpacingMeters = uniforms.cellSpacingDomainWeightAndFlags.x;
    const float domainSpanMeters = uniforms.cellSpacingDomainWeightAndFlags.y;
    float slopeThresholdTangent = uniforms.landslideThresholdsAndRunout.x;
    const float minimumFailureElevationMeters = uniforms.worldOriginAndPlanetaryFlags.w + 180.0;
    const uint triggerSeed = uniforms.passModeDimensionIterationAndSeed.w ^ uniforms.landslideSeedAndCounts.x;
    const float2 worldOrigin = uniforms.worldOriginAndPlanetaryFlags.xy;
    const float offsetFractionEast = 0.18 + 0.64 * hashLatticeCellUnit(worldCell, triggerSeed ^ 0x4C4E5831u);
    const float offsetFractionSouth = 0.18 + 0.64 * hashLatticeCellUnit(worldCell, triggerSeed ^ 0x4C4E5932u);
    candidateWorldMetersOut =
        (float2(worldCell) + float2(offsetFractionEast, offsetFractionSouth)) * landslideWorldCellSpanMeters;
    downslopeUnitOut = float2(0.0, 0.0);

    const float maximumGridIndex = max(float(gridDimension - 1u), 1.0);
    const int borderMarginTexels = 2;
    const int maximumValidTexel = int(gridDimension) - 1 - borderMarginTexels;
    const float2 normalizedInTile =
        domainHorizontalToGridNormalized(candidateWorldMetersOut - worldOrigin, domainSpanMeters);
    const int2 candidateTexel = int2(round(normalizedInTile * maximumGridIndex));
    if (candidateTexel.x < borderMarginTexels || candidateTexel.x > maximumValidTexel ||
        candidateTexel.y < borderMarginTexels || candidateTexel.y > maximumValidTexel) {
        return false;
    }
    if (uniforms.planetaryExtendedModulators.x > 0.5) {
        const float2 candidateWeightCoordinate =
            computeOperatorWeightsTextureCoordinate(uint2(candidateTexel), gridDimension, domainSpanMeters);
        const float candidateMassWastingWeight =
            operatorWeightsBTexture.SampleLevel(candidateWeightCoordinate, 0.0).w;
        const float candidateAnchorWeight =
            operatorWeightsCTexture.SampleLevel(candidateWeightCoordinate, 0.0).w;
        if (candidateMassWastingWeight <= 0.03) {
            return false;
        }
        slopeThresholdTangent *= lerp(1.0, 0.80, saturate(candidateAnchorWeight));
    }
    const float4 evaluated = evaluateLandslideCandidateScore(
        sourceElevationTexture, sourceSurfaceMaterialTexture, candidateTexel, gridDimension, cellSpacingMeters,
        slopeThresholdTangent, minimumFailureElevationMeters, worldCell, triggerSeed);
    if (evaluated.x <= 0.25) {
        return false;
    }
    downslopeUnitOut = evaluated.yz;
    return true;
}

void commitPlanetaryLandslideExcavation(uint2 pixelCoordinate, float centerElevation, float4 centerMaterial,
                                        float4 centerExtended, float totalExcavatedMeters, float2 selectedRunoutDirection,
                                        float operatorWeight, float edgeBorderFade,
                                        WTexture2D<float> destinationElevationTexture,
                                        WTexture2D<float4> destinationSurfaceMaterialTexture,
                                        WTexture2D<float4> destinationExtendedStateTexture,
                                        WTexture2D<float4> destinationTransientFlowTexture) {
    const float clampedCarvedMeters =
        min(totalExcavatedMeters * operatorWeight * edgeBorderFade, max(centerElevation - 24.0, 0.0));
    destinationElevationTexture.Store(pixelCoordinate, max(centerElevation - clampedCarvedMeters, 16.0));
    destinationSurfaceMaterialTexture.Store(pixelCoordinate, centerMaterial);
    destinationExtendedStateTexture.Store(pixelCoordinate, centerExtended);
    destinationTransientFlowTexture.Store(
        pixelCoordinate,
        float4(clampedCarvedMeters, clampedCarvedMeters, selectedRunoutDirection.x, selectedRunoutDirection.y));
}

// Fallback per-pixel world-locked planetary landslide nucleation for domains whose workgroup exceeds 2,800 m.
void evaluatePlanetaryWorldLockedLandslideExcavation(
    Sampler2D sourceElevationTexture, Sampler2D sourceSurfaceMaterialTexture, Sampler2D operatorWeightsBTexture,
    Sampler2D operatorWeightsCTexture, uint2 pixelCoordinate, uint gridDimension, float centerElevation,
    float4 centerMaterial, float4 centerExtended, float effectiveOperatorWeight, MesoExtendedOperatorUniforms uniforms,
    WTexture2D<float> destinationElevationTexture, WTexture2D<float4> destinationSurfaceMaterialTexture,
    WTexture2D<float4> destinationExtendedStateTexture, WTexture2D<float4> destinationTransientFlowTexture) {
    static const float landslideWorldCellSpanMeters = 2800.0;
    const float domainSpanMeters = uniforms.cellSpacingDomainWeightAndFlags.y;
    const float operatorWeight = effectiveOperatorWeight;
    const float headscarpDropMeters = uniforms.landslideThresholdsAndRunout.y;
    const uint triggerSeed = uniforms.passModeDimensionIterationAndSeed.w ^ uniforms.landslideSeedAndCounts.x;
    const float2 domainHorizontalMeters =
        texelCoordinateToWorldHorizontal(pixelCoordinate, gridDimension, domainSpanMeters,
                                         uniforms.worldOriginAndPlanetaryFlags.xy);
    const float edgeBorderFade = computeGridEdgeFade(pixelCoordinate, gridDimension, 0.46, 0.495);
    const int2 baseWorldCell = int2(floor(domainHorizontalMeters / landslideWorldCellSpanMeters));
    const float headscarpExtentScale = clamp(headscarpDropMeters / 168.0, 0.56, 1.18);
    const float scarLengthMeters = 1080.0 * headscarpExtentScale;
    const float scarHalfWidthMeters = 600.0 * headscarpExtentScale;
    const float maximumInfluenceRadiusSquared =
        (scarLengthMeters + scarHalfWidthMeters) * (scarLengthMeters + scarHalfWidthMeters);

    float totalExcavatedMeters = 0.0;
    float2 selectedRunoutDirection = float2(0.0, 0.0);
    [unroll]
    for (int offsetSouth = -1; offsetSouth <= 1; ++offsetSouth) {
        [unroll]
        for (int offsetEast = -1; offsetEast <= 1; ++offsetEast) {
            const int2 worldCell = baseWorldCell + int2(offsetEast, offsetSouth);
            float2 candidateWorldMeters = float2(0.0, 0.0);
            float2 downslopeUnit = float2(0.0, 0.0);
            if (!evaluatePlanetaryWorldLockedLandslideCellCandidate(
                    sourceElevationTexture, sourceSurfaceMaterialTexture, operatorWeightsBTexture,
                    operatorWeightsCTexture, worldCell, gridDimension, uniforms, candidateWorldMeters,
                    downslopeUnit)) {
                continue;
            }
            const float2 offsetToCandidate = domainHorizontalMeters - candidateWorldMeters;
            if (dot(offsetToCandidate, offsetToCandidate) > maximumInfluenceRadiusSquared) {
                continue;
            }
            const uint cellScarSeed =
                triggerSeed ^ (uint(worldCell.x) * 73856093u) ^ (uint(worldCell.y) * 19349663u);
            const float carvedMeters = evaluateArcuateHeadscarpCarveMeters(
                domainHorizontalMeters, candidateWorldMeters, downslopeUnit, headscarpDropMeters, scarLengthMeters,
                scarHalfWidthMeters, cellScarSeed);
            if (carvedMeters > totalExcavatedMeters) {
                totalExcavatedMeters = carvedMeters;
                selectedRunoutDirection = downslopeUnit;
            }
        }
    }
    commitPlanetaryLandslideExcavation(
        pixelCoordinate, centerElevation, centerMaterial, centerExtended, totalExcavatedMeters, selectedRunoutDirection,
        operatorWeight, edgeBorderFade, destinationElevationTexture, destinationSurfaceMaterialTexture,
        destinationExtendedStateTexture, destinationTransientFlowTexture);
}
