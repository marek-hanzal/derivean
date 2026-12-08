#include "simulation/SurfaceDomainLedgerCommon.slang"

struct LedgerAccumulateUniforms {
    uint targetDomainIndex;
    uint scratchStartOffset;
    uint scratchEntryCount;
    uint scratchRadiatedEnthalpyResidualStartOffset;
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

groupshared float4 sharedTransferSum[256];
groupshared float sharedRadiatedEnthalpyResidualSum[256];

// The tree reduces this event's boundary/shift transfers before adding them to the split cumulative ledger.
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    const uint residualStartOffset = uniforms.scratchRadiatedEnthalpyResidualStartOffset;
    const bool hasRadiatedEnthalpyResidual = residualStartOffset != 0u;
    float4 localTransfer = float4(0.0);
    float localRadiatedEnthalpyResidual = 0.0;
    for (uint offset = laneIndex; offset < uniforms.scratchEntryCount; offset += 256u) {
        localTransfer += groupFluxScratch[uniforms.scratchStartOffset + offset];
        if (hasRadiatedEnthalpyResidual) {
            localRadiatedEnthalpyResidual += groupFluxScratch[residualStartOffset + offset].x;
        }
    }
    sharedTransferSum[laneIndex] = localTransfer;
    if (hasRadiatedEnthalpyResidual) {
        sharedRadiatedEnthalpyResidualSum[laneIndex] = localRadiatedEnthalpyResidual;
    }
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedTransferSum[laneIndex] += sharedTransferSum[laneIndex + stride];
            if (hasRadiatedEnthalpyResidual) {
                sharedRadiatedEnthalpyResidualSum[laneIndex] += sharedRadiatedEnthalpyResidualSum[laneIndex + stride];
            }
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (laneIndex == 0u) {
        recordSurfaceBoundaryTransfer(
            domainBoundaryLedger,
            uniforms.targetDomainIndex,
            sharedTransferSum[0],
            hasRadiatedEnthalpyResidual ? sharedRadiatedEnthalpyResidualSum[0] : 0.0
        );
    }
}
