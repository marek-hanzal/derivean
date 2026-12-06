struct LedgerAccumulateUniforms {
    uint targetDomainIndex;
    uint scratchStartOffset;
    uint scratchEntryCount;
    uint reservedPadding;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<LedgerAccumulateUniforms> uniforms : register(b0, space2);
StructuredBuffer<float4> groupFluxScratch : register(t0, space0);
RWStructuredBuffer<float4> domainBoundaryLedger : register(u0, space1);
#else
ConstantBuffer<LedgerAccumulateUniforms> uniforms;
StructuredBuffer<float4> groupFluxScratch;
RWStructuredBuffer<float4> domainBoundaryLedger;
#endif

groupshared float sharedVolumeSum[256];
groupshared float sharedEnthalpySum[256];
groupshared float sharedRadiatedEnthalpySum[256];

// Single-workgroup tree reduction accumulating exact GPU boundary/shift volume, enthalpy, and
// shifted-radiative-accumulator transfers into domainBoundaryLedger[targetDomainIndex].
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
        float4 ledgerEntry = domainBoundaryLedger[uniforms.targetDomainIndex];
        ledgerEntry.x += sharedVolumeSum[0];
        ledgerEntry.y += sharedEnthalpySum[0];
        ledgerEntry.z += sharedRadiatedEnthalpySum[0];
        ledgerEntry.w += 1.0;
        domainBoundaryLedger[uniforms.targetDomainIndex] = ledgerEntry;
    }
}
