#include "simulation/SurfaceDomainLedgerCommon.slang"

struct LedgerAccumulateUniforms {
    uint targetDomainIndex;
    uint scratchStartOffset;
    uint scratchEntryCount;
    uint reservedPadding;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<LedgerAccumulateUniforms> uniforms : register(b0, space2);
StructuredBuffer<float4> groupFluxScratch : register(t0, space0);
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger : register(u0, space1);
#else
ConstantBuffer<LedgerAccumulateUniforms> uniforms;
StructuredBuffer<float4> groupFluxScratch;
RWStructuredBuffer<SurfaceDomainLedgerEntry> domainBoundaryLedger;
#endif

groupshared float sharedVolumeSum[256];
groupshared float sharedEnthalpySum[256];
groupshared float sharedRadiatedEnthalpySum[256];

// The tree reduces this event's boundary/shift transfers before adding them to the split cumulative ledger.
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    float localVolume = 0.0;
    float localEnthalpy = 0.0;
    float localRadiatedEnthalpy = 0.0;

    for (uint offset = laneIndex; offset < uniforms.scratchEntryCount; offset += 256u) {
        const float4 entry = groupFluxScratch[uniforms.scratchStartOffset + offset];
        localVolume += entry.x;
        localEnthalpy += entry.y;
        localRadiatedEnthalpy += entry.z;
    }

    sharedVolumeSum[laneIndex] = localVolume;
    sharedEnthalpySum[laneIndex] = localEnthalpy;
    sharedRadiatedEnthalpySum[laneIndex] = localRadiatedEnthalpy;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedVolumeSum[laneIndex] += sharedVolumeSum[laneIndex + stride];
            sharedEnthalpySum[laneIndex] += sharedEnthalpySum[laneIndex + stride];
            sharedRadiatedEnthalpySum[laneIndex] += sharedRadiatedEnthalpySum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (laneIndex == 0u) {
        recordSurfaceBoundaryTransfer(
            domainBoundaryLedger,
            uniforms.targetDomainIndex,
            float3(sharedVolumeSum[0], sharedEnthalpySum[0], sharedRadiatedEnthalpySum[0])
        );
    }
}
