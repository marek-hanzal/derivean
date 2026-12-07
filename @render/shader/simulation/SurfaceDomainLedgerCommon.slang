#pragma once

// Matches the two float4 blocks in SurfaceDomainLedgerEntry.hpp.
struct SurfaceDomainLedgerEntry {
    float4 volumeEnthalpyRadiationHighAndEventCount;
    float4 volumeEnthalpyRadiationLowAndReserved;
};

// Magnitude-ordered FastTwoSum (Dekker 1971, docs/credits.md).
float2 splitSurfaceLedgerSum(float first, float second) {
    const bool firstHasGreaterMagnitude = abs(first) >= abs(second);
    const float larger = firstHasGreaterMagnitude ? first : second;
    const float smaller = firstHasGreaterMagnitude ? second : first;
    precise float roundedSum = larger + smaller;
#ifdef DERIVEAN_DXIL
    precise float absorbedIncrement = roundedSum - larger;
#else
    // Slang's Metal output has no precise qualifier. Fusing the subtraction of the signed
    // magnitude preserves the rounded intermediate under Metal fast-math reassociation.
    const uint floatSignMask = 0x80000000u;
    const float oppositeSign = asfloat(asuint(-1.0f) ^ (asuint(larger) & floatSignMask));
    const float absorbedIncrement = fma(oppositeSign, abs(larger), roundedSum);
#endif
    precise float residue = smaller - absorbedIncrement;
    return float2(roundedSum, residue);
}

void addSurfaceLedgerMeasure(inout float highPart, inout float lowPart, float increment) {
    if (increment == 0.0) {
        return;
    }
    // Split the new increment before merging the saved residue so a later large transfer
    // cannot round away a small contribution already carried in the low part.
    const float2 added = splitSurfaceLedgerSum(highPart, increment);
    precise float residualSum = added.y + lowPart;
    const float2 normalized = splitSurfaceLedgerSum(added.x, residualSum);
    highPart = normalized.x;
    lowPart = normalized.y;
}

void recordSurfaceBoundaryTransfer(
    RWStructuredBuffer<SurfaceDomainLedgerEntry> ledger,
    uint domainIndex,
    float3 integratedTransfer
) {
    SurfaceDomainLedgerEntry entry = ledger[domainIndex];
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationHighAndEventCount.x, entry.volumeEnthalpyRadiationLowAndReserved.x, integratedTransfer.x
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationHighAndEventCount.y, entry.volumeEnthalpyRadiationLowAndReserved.y, integratedTransfer.y
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationHighAndEventCount.z, entry.volumeEnthalpyRadiationLowAndReserved.z, integratedTransfer.z
    );
    entry.volumeEnthalpyRadiationHighAndEventCount.w += 1.0;
    ledger[domainIndex] = entry;
}
