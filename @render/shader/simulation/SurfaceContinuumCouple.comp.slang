#include "simulation/PhaseEquilibriumCommon.slang"

struct SurfaceCellState {
    float4 depthMomentumTemperature;
    float4 enthalpyAndRates;
    float4 substrateAndMaterial;
};

struct CouplingUniforms {
    uint fineDomainIndex;
    uint coarseDomainIndex;
    uint couplingDirection; // 0 = Coarse -> Fine halo relaxation, 1 = Fine -> Coarse conservative 8x8 restriction
    uint dispatchGroupCountX;
    float fineReferenceDepthMeters;
    float coarseReferenceDepthMeters;
    float boundaryBlendWeight;
    float restrictionBlendWeight;
    float targetDomainCellAreaSquareMeters;
    float relativeOffsetEastCoarseCells;
    float relativeOffsetNorthCoarseCells;
    float reservedPadding2;
    uint ringMinimumEastIndex;
    uint ringMaximumEastIndex;
    uint ringMinimumNorthIndex;
    uint ringMaximumNorthIndex;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CouplingUniforms> uniforms : register(b0, space2);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<CouplingUniforms> uniforms;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kDomainDimension = 512u;
static const uint kCellsPerDomain = 512u * 512u;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];

uint computeFlatCellIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + (northIndex & 511u) * kDomainDimension + (eastIndex & 511u);
}

// Maps compact 1D perimeter workgroup index [0..495] to its 2D (groupEast, groupNorth) tile covering
// exclusively the 16-cell border halo around a 512x512 domain (496 tiles vs 4,096 full-grid tiles = 8.25x fewer).
uint2 resolvePerimeterGroupCoordinates(uint linearGroupIndex) {
    if (linearGroupIndex < 128u) {
        return uint2(linearGroupIndex & 63u, linearGroupIndex >> 6u);
    }
    if (linearGroupIndex < 256u) {
        const uint offset = linearGroupIndex - 128u;
        return uint2(offset & 63u, 62u + (offset >> 6u));
    }
    if (linearGroupIndex < 376u) {
        const uint offset = linearGroupIndex - 256u;
        return uint2(offset & 1u, 2u + (offset >> 1u));
    }
    const uint offset = linearGroupIndex - 376u;
    return uint2(62u + (offset & 1u), 2u + (offset >> 1u));
}

// Race-free two-way Adaptive Mesh Refinement coupling between 8:1 power-of-two 512x512 GPU domains
// (Berger & Oliger 1984) with exact workgroup-reduced boundary volume & enthalpy accounting.
[shader("compute")]
[numthreads(8, 8, 1)]
void csMain(
    uint3 dispatchThreadIdentifier : SV_DispatchThreadID,
    uint3 groupIdentifier : SV_GroupID,
    uint3 localThreadIdentifier : SV_GroupThreadID,
    uint groupIndex : SV_GroupIndex
) {
    float localDeltaVolumeCubicMeters = 0.0;
    float localDeltaEnthalpyKelvinCubicMeters = 0.0;

    const uint fineDomain = uniforms.fineDomainIndex;
    const uint coarseDomain = uniforms.coarseDomainIndex;
    const float cellArea = uniforms.targetDomainCellAreaSquareMeters;

    if (uniforms.couplingDirection == 0u) {
        const uint2 borderGroup = resolvePerimeterGroupCoordinates(groupIdentifier.x);
        const uint eastIndex = borderGroup.x * 8u + localThreadIdentifier.x;
        const uint northIndex = borderGroup.y * 8u + localThreadIdentifier.y;
        if (eastIndex < kDomainDimension && northIndex < kDomainDimension) {
            const uint edgeDistance = min(
                min(eastIndex, kDomainDimension - 1u - eastIndex),
                min(northIndex, kDomainDimension - 1u - northIndex)
            );
            if (edgeDistance < 16u) {
                const float coarseContinuousEast =
                    224.0 + uniforms.relativeOffsetEastCoarseCells + (float(eastIndex) + 0.5) * 0.125 - 0.5;
                const float coarseContinuousNorth =
                    224.0 + uniforms.relativeOffsetNorthCoarseCells + (float(northIndex) + 0.5) * 0.125 - 0.5;
                const uint coarseEastBase = uint(floor(coarseContinuousEast));
                const uint coarseNorthBase = uint(floor(coarseContinuousNorth));
                const float weightEast = coarseContinuousEast - float(coarseEastBase);
                const float weightNorth = coarseContinuousNorth - float(coarseNorthBase);

                const SurfaceCellState sampleSouthWest = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase, coarseNorthBase)];
                const SurfaceCellState sampleSouthEast = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase + 1u, coarseNorthBase)];
                const SurfaceCellState sampleNorthWest = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase, coarseNorthBase + 1u)];
                const SurfaceCellState sampleNorthEast = surfaceStates[computeFlatCellIndex(coarseDomain, coarseEastBase + 1u, coarseNorthBase + 1u)];

                const float weightSouthWest = (1.0 - weightEast) * (1.0 - weightNorth);
                const float weightSouthEast = weightEast * (1.0 - weightNorth);
                const float weightNorthWest = (1.0 - weightEast) * weightNorth;
                const float weightNorthEast = weightEast * weightNorth;

                const float coarseDepthMeters =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.x +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.x +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.x +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.x;
                const float coarseTemperatureKelvin =
                    weightSouthWest * sampleSouthWest.depthMomentumTemperature.w +
                    weightSouthEast * sampleSouthEast.depthMomentumTemperature.w +
                    weightNorthWest * sampleNorthWest.depthMomentumTemperature.w +
                    weightNorthEast * sampleNorthEast.depthMomentumTemperature.w;
                const float coarseSpecificEnthalpy =
                    weightSouthWest * (sampleSouthWest.enthalpyAndRates.x / max(sampleSouthWest.depthMomentumTemperature.x, 0.05)) +
                    weightSouthEast * (sampleSouthEast.enthalpyAndRates.x / max(sampleSouthEast.depthMomentumTemperature.x, 0.05)) +
                    weightNorthWest * (sampleNorthWest.enthalpyAndRates.x / max(sampleNorthWest.depthMomentumTemperature.x, 0.05)) +
                    weightNorthEast * (sampleNorthEast.enthalpyAndRates.x / max(sampleNorthEast.depthMomentumTemperature.x, 0.05));
                const float coarseSolidFraction =
                    weightSouthWest * sampleSouthWest.enthalpyAndRates.w +
                    weightSouthEast * sampleSouthEast.enthalpyAndRates.w +
                    weightNorthWest * sampleNorthWest.enthalpyAndRates.w +
                    weightNorthEast * sampleNorthEast.enthalpyAndRates.w;
                const float safeCoarseDepth = max(coarseDepthMeters, 0.5);
                const float coarseVelocityEast =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.y +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.y +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.y +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.y) / safeCoarseDepth;
                const float coarseVelocityNorth =
                    (weightSouthWest * sampleSouthWest.depthMomentumTemperature.z +
                     weightSouthEast * sampleSouthEast.depthMomentumTemperature.z +
                     weightNorthWest * sampleNorthWest.depthMomentumTemperature.z +
                     weightNorthEast * sampleNorthEast.depthMomentumTemperature.z) / safeCoarseDepth;

                const float coarseAnomalyMeters = coarseDepthMeters - uniforms.coarseReferenceDepthMeters;
                const float targetFineDepthMeters =
                    max(uniforms.fineReferenceDepthMeters * 0.2, uniforms.fineReferenceDepthMeters + coarseAnomalyMeters);

                const float haloRamp = 1.0 - float(edgeDistance) / 16.0;
                const float baseBlendFactor = clamp(haloRamp * haloRamp * uniforms.boundaryBlendWeight, 0.0, 0.85);

                const uint fineFlatIndex = computeFlatCellIndex(fineDomain, eastIndex, northIndex);
                SurfaceCellState fineState = surfaceStates[fineFlatIndex];
                // Gate cross-resolution mass/enthalpy halo transfer by mobile fraction AND exposed exterior
                // reflux-ring eligibility + capacity (#77, Berger & Colella 1989 §3):
                // a molten fine interior surrounded by a frozen exterior coarse ring cannot create mass or
                // enthalpy that the exposed reflux ring is unable to supply.
                const float fineMobileFraction = computeMobileLiquidFraction(fineState.enthalpyAndRates.w);
                const float coarseMobileFraction = computeMobileLiquidFraction(coarseSolidFraction);
                const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.2);

                const uint faceCoarseEast = uint(clamp(
                    int(floor(224.0 + uniforms.relativeOffsetEastCoarseCells + (float(eastIndex) + 0.5) * 0.125)),
                    int(uniforms.ringMinimumEastIndex + 1u),
                    int(uniforms.ringMaximumEastIndex - 1u)
                ));
                const uint faceCoarseNorth = uint(clamp(
                    int(floor(224.0 + uniforms.relativeOffsetNorthCoarseCells + (float(northIndex) + 0.5) * 0.125)),
                    int(uniforms.ringMinimumNorthIndex + 1u),
                    int(uniforms.ringMaximumNorthIndex - 1u)
                ));

                float exteriorRingMobileFraction = 1.0;
                float availableExteriorDepth = 1.0e6;
                if (eastIndex < 16u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMinimumEastIndex, faceCoarseNorth)];
                    const float faceMobile = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
                    exteriorRingMobileFraction = min(exteriorRingMobileFraction, faceMobile);
                    availableExteriorDepth = min(availableExteriorDepth, max(0.0, faceCell.depthMomentumTemperature.x - minimumCoarseDepth) * faceMobile);
                }
                if (eastIndex >= 496u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, uniforms.ringMaximumEastIndex, faceCoarseNorth)];
                    const float faceMobile = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
                    exteriorRingMobileFraction = min(exteriorRingMobileFraction, faceMobile);
                    availableExteriorDepth = min(availableExteriorDepth, max(0.0, faceCell.depthMomentumTemperature.x - minimumCoarseDepth) * faceMobile);
                }
                if (northIndex < 16u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMinimumNorthIndex)];
                    const float faceMobile = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
                    exteriorRingMobileFraction = min(exteriorRingMobileFraction, faceMobile);
                    availableExteriorDepth = min(availableExteriorDepth, max(0.0, faceCell.depthMomentumTemperature.x - minimumCoarseDepth) * faceMobile);
                }
                if (northIndex >= 496u) {
                    const SurfaceCellState faceCell = surfaceStates[computeFlatCellIndex(coarseDomain, faceCoarseEast, uniforms.ringMaximumNorthIndex)];
                    const float faceMobile = computeMobileLiquidFraction(faceCell.enthalpyAndRates.w);
                    exteriorRingMobileFraction = min(exteriorRingMobileFraction, faceMobile);
                    availableExteriorDepth = min(availableExteriorDepth, max(0.0, faceCell.depthMomentumTemperature.x - minimumCoarseDepth) * faceMobile);
                }

                const float blendFactor =
                    baseBlendFactor * min(fineMobileFraction, min(coarseMobileFraction, exteriorRingMobileFraction));

                if (blendFactor > 0.0) {
                    const float previousDepthMeters = fineState.depthMomentumTemperature.x;
                    const float previousEnthalpy = fineState.enthalpyAndRates.x;

                    const float safeFineDepth = max(previousDepthMeters, 0.05);
                    float updatedDepthMeters = lerp(previousDepthMeters, targetFineDepthMeters, blendFactor);
                    // Cap fine draw so total halo inflow across 128 facing fine cells stays well within the
                    // exterior ring cell's available mobile depth above minimumCoarseDepth.
                    const float maxSupportedDepthIncrease = 0.25 * availableExteriorDepth;
                    if (updatedDepthMeters > previousDepthMeters + maxSupportedDepthIncrease) {
                        updatedDepthMeters = previousDepthMeters + maxSupportedDepthIncrease;
                    }
                    const float updatedTemperatureKelvin = lerp(fineState.depthMomentumTemperature.w, coarseTemperatureKelvin, blendFactor);
                    const float updatedSpecificEnthalpy = lerp(previousEnthalpy / safeFineDepth, coarseSpecificEnthalpy, blendFactor);
                    const float updatedSolidFraction = lerp(fineState.enthalpyAndRates.w, coarseSolidFraction, blendFactor);
                    const float updatedVelocityEast = lerp(fineState.depthMomentumTemperature.y / safeFineDepth, coarseVelocityEast, blendFactor);
                    const float updatedVelocityNorth = lerp(fineState.depthMomentumTemperature.z / safeFineDepth, coarseVelocityNorth, blendFactor);
                    const float updatedEnthalpy = updatedDepthMeters * updatedSpecificEnthalpy;

                    fineState.depthMomentumTemperature = float4(
                        updatedDepthMeters,
                        updatedDepthMeters * updatedVelocityEast,
                        updatedDepthMeters * updatedVelocityNorth,
                        updatedTemperatureKelvin
                    );
                    fineState.enthalpyAndRates.x = updatedEnthalpy;
                    fineState.enthalpyAndRates.w = updatedSolidFraction;
                    surfaceStates[fineFlatIndex] = fineState;

                    localDeltaVolumeCubicMeters = (updatedDepthMeters - previousDepthMeters) * cellArea;
                    localDeltaEnthalpyKelvinCubicMeters = (updatedEnthalpy - previousEnthalpy) * cellArea;
                }
            }
        }
    } else {
        const uint coarseEastIndex = 226u + dispatchThreadIdentifier.x;
        const uint coarseNorthIndex = 226u + dispatchThreadIdentifier.y;
        if (coarseEastIndex < 286u && coarseNorthIndex < 286u) {
            const uint fineStartEast = uint(clamp(
                int(round((float(coarseEastIndex) - 224.0 - uniforms.relativeOffsetEastCoarseCells) * 8.0)),
                0,
                504
            ));
            const uint fineStartNorth = uint(clamp(
                int(round((float(coarseNorthIndex) - 224.0 - uniforms.relativeOffsetNorthCoarseCells) * 8.0)),
                0,
                504
            ));

            float anomalySumMeters = 0.0;
            float temperatureSumKelvin = 0.0;
            float specificEnthalpySum = 0.0;
            float solidFractionSum = 0.0;
            float velocityEastSum = 0.0;
            float velocityNorthSum = 0.0;

            for (uint offsetNorth = 0u; offsetNorth < 8u; ++offsetNorth) {
                for (uint offsetEast = 0u; offsetEast < 8u; ++offsetEast) {
                    const SurfaceCellState fineSample =
                        surfaceStates[computeFlatCellIndex(fineDomain, fineStartEast + offsetEast, fineStartNorth + offsetNorth)];
                    const float fineDepthMeters = max(fineSample.depthMomentumTemperature.x, 0.05);
                    anomalySumMeters += fineDepthMeters - uniforms.fineReferenceDepthMeters;
                    temperatureSumKelvin += fineSample.depthMomentumTemperature.w;
                    specificEnthalpySum += fineSample.enthalpyAndRates.x / fineDepthMeters;
                    solidFractionSum += fineSample.enthalpyAndRates.w;
                    velocityEastSum += fineSample.depthMomentumTemperature.y / fineDepthMeters;
                    velocityNorthSum += fineSample.depthMomentumTemperature.z / fineDepthMeters;
                }
            }

            const float inverseBlockCellCount = 1.0 / 64.0;
            const float meanAnomalyMeters = anomalySumMeters * inverseBlockCellCount;
            const float meanTemperatureKelvin = temperatureSumKelvin * inverseBlockCellCount;
            const float meanSpecificEnthalpy = specificEnthalpySum * inverseBlockCellCount;
            const float meanSolidFraction = solidFractionSum * inverseBlockCellCount;
            const float meanVelocityEast = velocityEastSum * inverseBlockCellCount;
            const float meanVelocityNorth = velocityNorthSum * inverseBlockCellCount;

            const uint coarseFlatIndex = computeFlatCellIndex(coarseDomain, coarseEastIndex, coarseNorthIndex);
            SurfaceCellState coarseState = surfaceStates[coarseFlatIndex];
            const float previousDepthMeters = coarseState.depthMomentumTemperature.x;
            const float previousEnthalpy = coarseState.enthalpyAndRates.x;

            const float targetCoarseDepthMeters = max(
                uniforms.coarseReferenceDepthMeters * 0.2,
                uniforms.coarseReferenceDepthMeters + meanAnomalyMeters
            );
            const float restrictionBlend = uniforms.restrictionBlendWeight;
            const float safeOldCoarseDepth = max(previousDepthMeters, 0.5);
            const float updatedCoarseDepth = lerp(previousDepthMeters, targetCoarseDepthMeters, restrictionBlend);
            const float updatedCoarseTemperature = lerp(coarseState.depthMomentumTemperature.w, meanTemperatureKelvin, restrictionBlend);
            const float updatedCoarseSpecificEnthalpy =
                lerp(previousEnthalpy / safeOldCoarseDepth, meanSpecificEnthalpy, restrictionBlend);
            const float updatedCoarseSolidFraction = lerp(coarseState.enthalpyAndRates.w, meanSolidFraction, restrictionBlend);
            const float updatedCoarseVelocityEast =
                lerp(coarseState.depthMomentumTemperature.y / safeOldCoarseDepth, meanVelocityEast, restrictionBlend);
            const float updatedCoarseVelocityNorth =
                lerp(coarseState.depthMomentumTemperature.z / safeOldCoarseDepth, meanVelocityNorth, restrictionBlend);
            const float updatedCoarseEnthalpy = updatedCoarseDepth * updatedCoarseSpecificEnthalpy;

            coarseState.depthMomentumTemperature = float4(
                updatedCoarseDepth,
                updatedCoarseDepth * updatedCoarseVelocityEast,
                updatedCoarseDepth * updatedCoarseVelocityNorth,
                updatedCoarseTemperature
            );
            coarseState.enthalpyAndRates.x = updatedCoarseEnthalpy;
            coarseState.enthalpyAndRates.w = updatedCoarseSolidFraction;
            surfaceStates[coarseFlatIndex] = coarseState;

            localDeltaVolumeCubicMeters = (updatedCoarseDepth - previousDepthMeters) * cellArea;
            localDeltaEnthalpyKelvinCubicMeters = (updatedCoarseEnthalpy - previousEnthalpy) * cellArea;
        }
    }

    sharedDeltaVolume[groupIndex] = localDeltaVolumeCubicMeters;
    sharedDeltaEnthalpy[groupIndex] = localDeltaEnthalpyKelvinCubicMeters;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = groupIdentifier.y * uniforms.dispatchGroupCountX + groupIdentifier.x;
        groupFluxScratch[scratchSlot] = float4(sharedDeltaVolume[0], sharedDeltaEnthalpy[0], 0.0, 0.0);
    }
}
