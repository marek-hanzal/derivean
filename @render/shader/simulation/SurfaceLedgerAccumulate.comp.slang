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

// Single-workgroup tree reduction accumulating exact GPU boundary/shift volume and enthalpy transfers
// into domainBoundaryLedger[targetDomainIndex] (x = cumulativeVolumeCubicMeters, y = cumulativeEnthalpyKelvinCubicMeters).
[shader("compute")]
[numthreads(256, 1, 1)]
void csMain(uint3 localThreadIdentifier : SV_GroupThreadID) {
    const uint laneIndex = localThreadIdentifier.x;
    float localVolume = 0.0;
    float localEnthalpy = 0.0;

    for (uint offset = laneIndex; offset < uniforms.scratchEntryCount; offset += 256u) {
        const float4 entry = groupFluxScratch[uniforms.scratchStartOffset + offset];
        localVolume += entry.x;
        localEnthalpy += entry.y;
    }

    sharedVolumeSum[laneIndex] = localVolume;
    sharedEnthalpySum[laneIndex] = localEnthalpy;
    GroupMemoryBarrierWithGroupSync();

    for (uint stride = 128u; stride > 0u; stride >>= 1u) {
        if (laneIndex < stride) {
            sharedVolumeSum[laneIndex] += sharedVolumeSum[laneIndex + stride];
            sharedEnthalpySum[laneIndex] += sharedEnthalpySum[laneIndex + stride];
        }
        GroupMemoryBarrierWithGroupSync();
    }

    if (laneIndex == 0u) {
        float4 ledgerEntry = domainBoundaryLedger[uniforms.targetDomainIndex];
        ledgerEntry.x += sharedVolumeSum[0];
        ledgerEntry.y += sharedEnthalpySum[0];
        ledgerEntry.z += 1.0;
        ledgerEntry.w = sharedVolumeSum[0];
        domainBoundaryLedger[uniforms.targetDomainIndex] = ledgerEntry;
    }
}
