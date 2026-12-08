#include "simulation/SurfaceContinuumCommon.slang"
#include "simulation/SurfaceCouplingRing.slang"
#include "simulation/SurfaceDomainLedgerCommon.slang"

struct CouplingRefluxUniforms {
    uint fineDomainIndex;
    uint coarseDomainIndex;
    uint scratchStartOffset;
    uint scratchEntryCount;
    float coarseReferenceDepthMeters;
    float coarseCellAreaSquareMeters;
    float reservedPadding0;
    float reservedPadding1;
    uint ringMinimumEastIndex;
    uint ringMaximumEastIndex;
    uint ringMinimumNorthIndex;
    uint ringMaximumNorthIndex;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CouplingRefluxUniforms> uniforms : register(b0, space2);
StructuredBuffer<float4> groupFluxScratch : register(t0, space0);
StructuredBuffer<GpuMaterialParameters> materialTable : register(t1, space0);
RWStructuredBuffer<SurfaceCellState> surfaceStates : register(u0, space1);
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger : register(u1, space1);
#else
ConstantBuffer<CouplingRefluxUniforms> uniforms;
StructuredBuffer<float4> groupFluxScratch;
StructuredBuffer<GpuMaterialParameters> materialTable;
RWStructuredBuffer<SurfaceCellState> surfaceStates;
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger;
#endif

groupshared float4 sharedFineTransfer[256];
groupshared uint sharedLocalVolumeOrEnthalpy[256];
groupshared float3 sharedMomentumBudget[256];
groupshared float2 sharedCoarseTransfer[256];

uint computeRefluxCellIndex(uint ringIndex) {
    const uint2 coordinate = resolveExteriorRingCoordinates(
        ringIndex, uniforms.ringMinimumEastIndex, uniforms.ringMaximumEastIndex,
        uniforms.ringMinimumNorthIndex, uniforms.ringMaximumNorthIndex
    );
    return computeCellFlatIndex(uniforms.coarseDomainIndex, coordinate.x, coordinate.y);
}

float computeRefluxDepth(float previousDepth, float pairedVolume) {
    const float minimumCoarseDepth = max(1.0e-3, uniforms.coarseReferenceDepthMeters * 0.15);
    return max(min(previousDepth, minimumCoarseDepth), previousDepth + pairedVolume / uniforms.coarseCellAreaSquareMeters);
}

float2 computeAdvectedMomentum(float2 previousMomentum, float previousDepth, float updatedDepth) {
    if (updatedDepth <= kDryDepthThresholdMeters) {
        return float2(0.0);
    }
    return (updatedDepth == previousDepth) ? previousMomentum : previousMomentum * (updatedDepth / previousDepth);
}

float applyLocalRefluxEnthalpy(
    inout SurfaceCellState coarseState, float updatedDepth, float requestedEnthalpyChange, out bool isRheologicallyLocked
) {
    const uint currentMaterialIndex = min(uint(coarseState.substrateAndMaterial.y + 0.5), 127u);
    const uint thermodynamicMaterialIndex = resolveStoredThermodynamicMaterialIndex(
        coarseState.precisionAndThermodynamics.z, currentMaterialIndex, materialTable
    );
    const GpuMaterialParameters material = materialTable[thermodynamicMaterialIndex];
    const float minimumSpecificEnthalpy = computeMinimumSpecificEnthalpyEquivalentKelvin(material);
    const float maximumSpecificEnthalpy = computeMaximumSpecificEnthalpyEquivalentKelvin(material);
    float enthalpyHigh = coarseState.enthalpyAndRates.x;
    float enthalpyLow = coarseState.precisionAndThermodynamics.x;
    // The face limits reserve this headroom before the halo writes. Clamp the paired increment
    // locally to cover rounding at the bounds, retaining the stored residual in the carry.
    const float minimumEnthalpyChange = -computeDoubleSingleProductResidual(
        enthalpyHigh, enthalpyLow, updatedDepth, minimumSpecificEnthalpy
    );
    const float maximumEnthalpyChange = -computeDoubleSingleProductResidual(
        enthalpyHigh, enthalpyLow, updatedDepth, maximumSpecificEnthalpy
    );
    const float appliedEnthalpyChange = clamp(requestedEnthalpyChange, minimumEnthalpyChange, maximumEnthalpyChange);
    addDoubleSingleFastMathSafe(enthalpyHigh, enthalpyLow, appliedEnthalpyChange);
    const float specificEnthalpy = clamp(
        (enthalpyHigh + enthalpyLow) / updatedDepth, minimumSpecificEnthalpy, maximumSpecificEnthalpy
    );
    float temperatureKelvin;
    float solidFraction;
    uint equilibratedMaterialIndex;
    equilibratePhaseFromEnthalpy(
        specificEnthalpy, material, thermodynamicMaterialIndex, temperatureKelvin,
        solidFraction, equilibratedMaterialIndex, isRheologicallyLocked
    );
    coarseState.depthMomentumTemperature.w = temperatureKelvin;
    coarseState.substrateAndMaterial.y = float(preserveDifferentiatedSolidMaterialIndex(
        currentMaterialIndex, coarseState.enthalpyAndRates.w, equilibratedMaterialIndex, isRheologicallyLocked, materialTable
    ));
    coarseState.enthalpyAndRates.x = enthalpyHigh;
    coarseState.enthalpyAndRates.w = solidFraction;
    coarseState.precisionAndThermodynamics.x = enthalpyLow;
    coarseState.precisionAndThermodynamics.z = float(thermodynamicMaterialIndex);
    return appliedEnthalpyChange;
}

// Each scratch entry pairs the fine mass and enthalpy changes with the facing exterior coarse cell
// (Berger & Colella 1989 §3). Only the residual impulse uses the ring-wide momentum reservoir (#177).
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    const float coarseArea = uniforms.coarseCellAreaSquareMeters;
    const uint ringCellCount = uniforms.scratchEntryCount;
    float4 fineTransfer = float4(0.0);
    uint hasLocalVolumeOrEnthalpy = 0u;
    for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
        const float4 transfer = groupFluxScratch[uniforms.scratchStartOffset + ringIndex];
        fineTransfer += transfer;
        hasLocalVolumeOrEnthalpy |= any(transfer.xy != float2(0.0)) ? 1u : 0u;
    }
    sharedFineTransfer[laneIndex] = fineTransfer;
    sharedLocalVolumeOrEnthalpy[laneIndex] = hasLocalVolumeOrEnthalpy;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedFineTransfer[laneIndex] += sharedFineTransfer[laneIndex + stride];
            sharedLocalVolumeOrEnthalpy[laneIndex] |= sharedLocalVolumeOrEnthalpy[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const float4 totalFineTransfer = sharedFineTransfer[0];
    const bool hasThermalOrVolumeTransfer = sharedLocalVolumeOrEnthalpy[0] != 0u;
    if (laneIndex == 0u) {
        recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.fineDomainIndex, float4(totalFineTransfer.xy, 0.0, 0.0));
    }
    if (!hasThermalOrVolumeTransfer && all(totalFineTransfer.zw == float2(0.0))) {
        if (laneIndex == 0u) {
            recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.coarseDomainIndex, float4(0.0));
        }
        return;
    }

    // Reconcile advection of existing coarse momentum after the local volume changes so that
    // the remaining paired impulse still uses the complete wet mobile reservoir.
    float3 momentumBudget = float3(0.0);
    for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
        const SurfaceCellState previous = surfaceStates[computeRefluxCellIndex(ringIndex)];
        const float previousDepth = computeWetColumnDepthMeters(previous.depthMomentumTemperature.x);
        const float mobileFraction = computeMobileLiquidFraction(previous.enthalpyAndRates.w);
        if (previousDepth <= 0.0 || mobileFraction <= 0.0) {
            continue;
        }
        const float pairedVolume = -groupFluxScratch[uniforms.scratchStartOffset + ringIndex].x;
        const float updatedDepth = computeRefluxDepth(previousDepth, pairedVolume);
        const float2 previousMomentum = previous.depthMomentumTemperature.yz;
        const float2 advectedMomentum = computeAdvectedMomentum(previousMomentum, previousDepth, updatedDepth);
        momentumBudget += float3((advectedMomentum - previousMomentum) * coarseArea,
            computeWetColumnDepthMeters(updatedDepth) * mobileFraction * coarseArea);
    }
    sharedMomentumBudget[laneIndex] = momentumBudget;
    GroupMemoryBarrierWithGroupSync();
    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedMomentumBudget[laneIndex] += sharedMomentumBudget[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }
    const float totalMomentumWeight = sharedMomentumBudget[0].z;
    const float2 residualMomentum = -totalFineTransfer.zw - sharedMomentumBudget[0].xy;
    const float2 impulsePerMobileVolume = (totalMomentumWeight > 0.0) ? residualMomentum / totalMomentumWeight : float2(0.0);

    float2 coarseTransfer = float2(0.0);
    for (uint ringIndex = laneIndex; ringIndex < ringCellCount; ringIndex += 256u) {
        const float2 pairedTransfer = -groupFluxScratch[uniforms.scratchStartOffset + ringIndex].xy;
        const bool updateVolumeOrEnthalpy = any(pairedTransfer != float2(0.0));
        if (!updateVolumeOrEnthalpy && all(impulsePerMobileVolume == float2(0.0))) {
            continue;
        }
        const uint cellIndex = computeRefluxCellIndex(ringIndex);
        SurfaceCellState coarseState = surfaceStates[cellIndex];
        const float previousDepth = computeWetColumnDepthMeters(coarseState.depthMomentumTemperature.x);
        const float mobileFraction = computeMobileLiquidFraction(coarseState.enthalpyAndRates.w);
        if (previousDepth <= 0.0 || mobileFraction <= 0.0) {
            continue;
        }
        const float updatedDepth = computeRefluxDepth(previousDepth, pairedTransfer.x);
        float appliedEnthalpyChange = 0.0;
        bool isRheologicallyLocked = false;
        if (updateVolumeOrEnthalpy) {
            appliedEnthalpyChange = applyLocalRefluxEnthalpy(
                coarseState, updatedDepth, pairedTransfer.y / coarseArea, isRheologicallyLocked
            );
        }
        const float2 advectedMomentum = computeAdvectedMomentum(
            coarseState.depthMomentumTemperature.yz, previousDepth, updatedDepth
        );
        coarseState.depthMomentumTemperature.x = updatedDepth;
        coarseState.depthMomentumTemperature.yz = isRheologicallyLocked ? float2(0.0) :
            advectedMomentum + (computeWetColumnDepthMeters(updatedDepth) * mobileFraction) * impulsePerMobileVolume;
        surfaceStates[cellIndex] = coarseState;
        coarseTransfer += float2(updatedDepth - previousDepth, appliedEnthalpyChange) * coarseArea;
    }

    if (hasThermalOrVolumeTransfer) {
        sharedCoarseTransfer[laneIndex] = coarseTransfer;
        GroupMemoryBarrierWithGroupSync();
        for (uint stride = 128u; stride > 0u; stride >>= 1u) {
            if (laneIndex < stride) {
                sharedCoarseTransfer[laneIndex] += sharedCoarseTransfer[laneIndex + stride];
            }
            GroupMemoryBarrierWithGroupSync();
        }
    }
    if (laneIndex == 0u) {
        const float2 totalCoarseTransfer = hasThermalOrVolumeTransfer ? sharedCoarseTransfer[0] : float2(0.0);
        recordSurfaceBoundaryTransfer(domainBoundaryLedger, uniforms.coarseDomainIndex, float4(totalCoarseTransfer, 0.0, 0.0));
    }
}
