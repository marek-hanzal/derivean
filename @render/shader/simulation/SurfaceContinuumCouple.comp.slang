// Two-way 8x8 AMR boundary coupling shares ring indexing and workgroup transfer accounting (Berger & Colella 1989 §3). (283 lines)
#include "simulation/radiation/RadiativeBudgetArithmetic.slang"
#include "simulation/material/SpecificEnthalpy.slang"
#include "simulation/material/PhaseEquilibrium.slang"
#include "simulation/DoubleSingleCommon.slang"
#include "simulation/surface/SurfaceGridAddressing.slang"
#include "simulation/SurfaceCellState.slang"
#include "simulation/surface/transport/SurfaceTransportLimits.slang"
#include "simulation/SurfaceCouplingRing.slang"

struct CouplingUniforms {
    uint fineDomainIndex;
    uint coarseDomainIndex;
    uint couplingDirection; // 0 = halo relaxation, 1 = 8x8 restriction, 2 = exterior momentum summary
    uint dispatchGroupCountX;
    float fineReferenceDepthMeters;
    float coarseReferenceDepthMeters;
    float boundaryBlendWeight;
    float restrictionBlendWeight;
    float targetDomainCellAreaSquareMeters;
    float relativeOffsetEastCoarseCells;
    float relativeOffsetNorthCoarseCells;
    uint scratchWriteStartOffset;
    uint ringMinimumEastIndex;
    uint ringMaximumEastIndex;
    uint ringMinimumNorthIndex;
    uint ringMaximumNorthIndex;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CouplingUniforms> uniforms : register(b0, space2);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t0, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<float4> groupFluxScratch : register(u1, space1);
#else
ConstantBuffer<CouplingUniforms> uniforms;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<float4> groupFluxScratch;
#endif

static const uint kSummarizeExteriorMomentum = 2u;
// A face supports up to 16 × 8 fine cells at 8:1 spacing. Each receives at most 1/128
// of the coarse mobile volume, equivalent to half the coarse mobile depth per fine area.
static const float kExteriorImpulseDepthShare = 0.5;

// Numerical regularization depth for halo velocity and specific enthalpy reconstruction.
static const float kHaloReconstructionDepthFloorMeters = 0.05;

groupshared float sharedDeltaVolume[64];
groupshared float sharedDeltaEnthalpy[64];
groupshared float sharedDeltaMomentumEast[64];
groupshared float sharedDeltaMomentumNorth[64];
groupshared float4 sharedCoarseInflow[64];

uint computeFlatCellIndex(uint domainIndex, uint eastIndex, uint northIndex) {
    return domainIndex * kCellsPerDomain + (northIndex & 511u) * kDomainDimension + (eastIndex & 511u);
}

#include "simulation/SurfaceCouplingHalo.slang"

// Race-free two-way Adaptive Mesh Refinement coupling between 8:1 power-of-two 512x512 GPU domains
// (Berger & Oliger 1984; Berger & Colella 1989 §3) with exact workgroup-reduced boundary volume,
// enthalpy, and paired momentum accounting.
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
    float localDeltaIntegratedMomentumEast = 0.0;
    float localDeltaIntegratedMomentumNorth = 0.0;
    float4 coarseInflow = float4(0.0);

    const uint fineDomain = uniforms.fineDomainIndex;
    const uint coarseDomain = uniforms.coarseDomainIndex;
    const float cellArea = uniforms.targetDomainCellAreaSquareMeters;

    if (uniforms.couplingDirection == kSummarizeExteriorMomentum) {
        const uint ringCellCount = countExteriorRingCells(
            uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
            uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
        );
        for (uint ringIndex = groupIndex; ringIndex < ringCellCount; ringIndex += 64u) {
            const uint2 coordinate = resolveExteriorRingCoordinates(
                ringIndex, uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
                uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
            );
            const SurfaceCellState ringCell = surfaceStates[computeFlatCellIndex(coarseDomain, coordinate.x, coordinate.y)];
            const float wetDepthMeters = computeWetColumnDepthMeters(ringCell.depthMomentumTemperature.x);
            if (wetDepthMeters > 0.0) {
                const float mobileArea = computeMobileLiquidFraction(ringCell.enthalpyAndRates.w) * cellArea;
                localDeltaVolumeCubicMeters += wetDepthMeters * mobileArea;
                localDeltaIntegratedMomentumEast += ringCell.depthMomentumTemperature.y * mobileArea;
                localDeltaIntegratedMomentumNorth += ringCell.depthMomentumTemperature.z * mobileArea;
            }
        }
    } else if (uniforms.couplingDirection == 0u) {
        const float4 transfer = relaxSurfaceHaloSegment(groupIdentifier.x, localThreadIdentifier.xy, coarseInflow);
        localDeltaVolumeCubicMeters = transfer.x;
        localDeltaEnthalpyKelvinCubicMeters = transfer.y;
        localDeltaIntegratedMomentumEast = transfer.z;
        localDeltaIntegratedMomentumNorth = transfer.w;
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

            const uint coarseFlatIndex = computeFlatCellIndex(coarseDomain, coarseEastIndex, coarseNorthIndex);
            SurfaceCellState coarseState = surfaceStates[coarseFlatIndex];
            const float previousDepthMeters = coarseState.depthMomentumTemperature.x;
            const float safeOldCoarseDepth = max(previousDepthMeters, 1.0e-3);
            const float previousEnthalpyHigh = coarseState.enthalpyAndRates.x;
            const float previousEnthalpyLow = coarseState.precisionAndThermodynamics.x;
            const float baseCoarseTheta = previousEnthalpyHigh / safeOldCoarseDepth;

            float fineDepthSum = 0.0;
            float anomalySumMeters = 0.0;
            float relativeEnthalpySum = 0.0;
            float momentumEastSum = 0.0;
            float momentumNorthSum = 0.0;
            float fineMaxMobileFraction = 0.0;

            // Reduce conserved child fields (h, h * deltaTheta, h * u, h * v) over the 8x8 fine block
            // so coarse restriction is depth-weighted and thermodynamically conservative (#77).
            for (uint offsetNorth = 0u; offsetNorth < 8u; ++offsetNorth) {
                for (uint offsetEast = 0u; offsetEast < 8u; ++offsetEast) {
                    const SurfaceCellState fineSample =
                        surfaceStates[computeFlatCellIndex(fineDomain, fineStartEast + offsetEast, fineStartNorth + offsetNorth)];
                    const float fineDepthMeters = max(fineSample.depthMomentumTemperature.x, 0.05);
                    fineDepthSum += fineDepthMeters;
                    anomalySumMeters += fineDepthMeters - uniforms.fineReferenceDepthMeters;
                    relativeEnthalpySum += computeDoubleSingleProductResidual(
                        fineSample.enthalpyAndRates.x,
                        fineSample.precisionAndThermodynamics.x,
                        fineDepthMeters,
                        baseCoarseTheta
                    );
                    momentumEastSum += fineSample.depthMomentumTemperature.y;
                    momentumNorthSum += fineSample.depthMomentumTemperature.z;
                    fineMaxMobileFraction = max(fineMaxMobileFraction, computeMobileLiquidFraction(fineSample.enthalpyAndRates.w));
                }
            }

            const float inverseBlockCellCount = 1.0 / 64.0;
            const float safeFineDepthSum = max(fineDepthSum, 1.0e-3);
            const float meanAnomalyMeters = anomalySumMeters * inverseBlockCellCount;
            const float conservativeFineRelativeTheta = relativeEnthalpySum / safeFineDepthSum;
            const float conservativeFineVelocityEast = momentumEastSum / safeFineDepthSum;
            const float conservativeFineVelocityNorth = momentumNorthSum / safeFineDepthSum;

            // Locked solid rock/ice with all-locked children undergoes zero hydrodynamic restriction (#86).
            const float coarseMobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
            if (coarseMobileFraction > 0.0 || fineMaxMobileFraction > 0.0) {
                const float targetCoarseDepthMeters = max(
                    uniforms.coarseReferenceDepthMeters * 0.2,
                    uniforms.coarseReferenceDepthMeters + meanAnomalyMeters
                );
                const float restrictionBlend = uniforms.restrictionBlendWeight;
                const float updatedCoarseDepth = lerp(previousDepthMeters, targetCoarseDepthMeters, restrictionBlend);
                // Blend conserved column enthalpy (h * theta) directly (Berger & Colella 1989 §3) in
                // cancellation-free 48-bit form relative to baseCoarseTheta (#77, #86).
                const float deltaCoarseEnthalpy = restrictionBlend * (
                    (targetCoarseDepthMeters - previousDepthMeters) * baseCoarseTheta +
                    targetCoarseDepthMeters * conservativeFineRelativeTheta -
                    previousEnthalpyLow
                );
                float updatedCoarseEnthalpyHigh = previousEnthalpyHigh;
                float updatedCoarseEnthalpyLow = previousEnthalpyLow;
                addDoubleSingleFastMathSafe(updatedCoarseEnthalpyHigh, updatedCoarseEnthalpyLow, deltaCoarseEnthalpy);

                const float updatedCoarseSpecificEnthalpy =
                    (updatedCoarseEnthalpyHigh + updatedCoarseEnthalpyLow) / max(updatedCoarseDepth, 1.0e-3);
                const uint coarseMatIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
                const uint coarseThermoIndex = resolveStoredThermodynamicMaterialIndex(
                    coarseState.precisionAndThermodynamics.z, coarseMatIndex, materialTable
                );
                const GpuMaterialParameters coarseMaterial = materialTable[coarseThermoIndex];

                // Mandatory Equilibration pass: derive coarse T, solidFraction, and material strictly from
                // the updated conserved enthalpy rather than averaging intensive phase fields (#77).
                float equilibratedTemperature = updatedCoarseSpecificEnthalpy;
                float equilibratedSolidFraction = coarseState.enthalpyAndRates.w;
                uint equilibratedMatIndex = coarseMatIndex;
                bool isCoarseLocked = false;
                equilibratePhaseFromEnthalpy(
                    updatedCoarseSpecificEnthalpy,
                    coarseMaterial,
                    coarseThermoIndex,
                    equilibratedTemperature,
                    equilibratedSolidFraction,
                    equilibratedMatIndex,
                    isCoarseLocked
                );
                equilibratedMatIndex = preserveDifferentiatedSolidMaterialIndex(
                    coarseMatIndex,
                    coarseState.enthalpyAndRates.w,
                    equilibratedMatIndex,
                    isCoarseLocked, materialTable
                );

                // Blend conserved momentum (h * u, h * v) directly (Berger & Colella 1989 §3).
                const float updatedCoarseMomentumEast = isCoarseLocked
                    ? 0.0
                    : lerp(coarseState.depthMomentumTemperature.y, targetCoarseDepthMeters * conservativeFineVelocityEast, restrictionBlend);
                const float updatedCoarseMomentumNorth = isCoarseLocked
                    ? 0.0
                    : lerp(coarseState.depthMomentumTemperature.z, targetCoarseDepthMeters * conservativeFineVelocityNorth, restrictionBlend);

                coarseState.depthMomentumTemperature = float4(
                    updatedCoarseDepth,
                    updatedCoarseMomentumEast,
                    updatedCoarseMomentumNorth,
                    equilibratedTemperature
                );
                coarseState.enthalpyAndRates.x = updatedCoarseEnthalpyHigh;
                coarseState.enthalpyAndRates.w = equilibratedSolidFraction;
                coarseState.substrateAndMaterial.y = float(equilibratedMatIndex);
                coarseState.precisionAndThermodynamics.x = updatedCoarseEnthalpyLow;
                coarseState.precisionAndThermodynamics.z = float(coarseThermoIndex);
                surfaceStates[coarseFlatIndex] = coarseState;

                localDeltaVolumeCubicMeters = (updatedCoarseDepth - previousDepthMeters) * cellArea;
                localDeltaEnthalpyKelvinCubicMeters = deltaCoarseEnthalpy * cellArea;
            }
        }
    }

    sharedDeltaVolume[groupIndex] = localDeltaVolumeCubicMeters;
    sharedDeltaEnthalpy[groupIndex] = localDeltaEnthalpyKelvinCubicMeters;
    sharedDeltaMomentumEast[groupIndex] = localDeltaIntegratedMomentumEast;
    sharedDeltaMomentumNorth[groupIndex] = localDeltaIntegratedMomentumNorth;
    const bool transfersHaloMaterial = uniforms.couplingDirection == 0u;
    if (transfersHaloMaterial) {
        sharedCoarseInflow[groupIndex] = coarseInflow;
    }
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 32u; stride > 0u; stride >>= 1u) {
        if (groupIndex < stride) {
            sharedDeltaVolume[groupIndex] += sharedDeltaVolume[groupIndex + stride];
            sharedDeltaEnthalpy[groupIndex] += sharedDeltaEnthalpy[groupIndex + stride];
            sharedDeltaMomentumEast[groupIndex] += sharedDeltaMomentumEast[groupIndex + stride];
            sharedDeltaMomentumNorth[groupIndex] += sharedDeltaMomentumNorth[groupIndex + stride];
            if (transfersHaloMaterial) {
                sharedCoarseInflow[groupIndex].xyz += sharedCoarseInflow[groupIndex + stride].xyz;
                sharedCoarseInflow[groupIndex].w = max(sharedCoarseInflow[groupIndex].w, sharedCoarseInflow[groupIndex + stride].w);
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (groupIndex == 0u) {
        const uint scratchSlot = uniforms.couplingDirection == kSummarizeExteriorMomentum
            ? kExteriorMomentumScratchStart + uniforms.fineDomainIndex
            : uniforms.scratchWriteStartOffset + groupIdentifier.y * uniforms.dispatchGroupCountX + groupIdentifier.x;
        // Direction 0 records a paired transfer for this exterior coarse cell.
        if (transfersHaloMaterial) {
            groupFluxScratch[kExteriorInflowScratchStart + scratchSlot] = sharedCoarseInflow[0];
        }
        // Fine-to-coarse restriction records no changes to either cumulative thermal source.
        groupFluxScratch[scratchSlot] = float4(
            sharedDeltaVolume[0],
            sharedDeltaEnthalpy[0],
            uniforms.couplingDirection == 1u ? 0.0 : sharedDeltaMomentumEast[0],
            uniforms.couplingDirection == 1u ? 0.0 : sharedDeltaMomentumNorth[0]
        );
    }
}
