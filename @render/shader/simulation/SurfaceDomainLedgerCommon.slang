#pragma once

// Matches the two float4 blocks and trailing event count in SurfaceDomainLedgerEntry.hpp.
struct SurfaceDomainLedgerEntry {
    float4 volumeEnthalpyRadiationGeothermalHigh;
    float4 volumeEnthalpyRadiationGeothermalLow;
    float accountingEventCount;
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

float2 subtractSurfaceLedgerParts(float2 next, float2 previous) {
#if defined(DERIVEAN_DXIL)
    precise float2 difference = next - previous;
#else
    // Subtract each component before summing so Metal fast math preserves the split parts.
    const uint floatSignMask = 0x80000000u;
    const float2 oppositeSigns = asfloat(asuint(float2(-1.0, -1.0)) ^ (asuint(previous) & floatSignMask));
    const float2 difference = fma(oppositeSigns, abs(previous), next);
#endif
    return difference;
}

float differenceOfSurfaceLedgerPairs(float2 next, float2 previous) {
    const float2 difference = subtractSurfaceLedgerParts(next, previous);
    return difference.x + difference.y;
}

void recordSurfaceBoundaryTransfer(
    RWStructuredBuffer<SurfaceDomainLedgerEntry> ledger,
    uint domainIndex,
    float4 integratedTransfer,
    float integratedRadiatedEnthalpyResidual = 0.0
) {
    SurfaceDomainLedgerEntry entry = ledger[domainIndex];
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.x, entry.volumeEnthalpyRadiationGeothermalLow.x, integratedTransfer.x
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.y, entry.volumeEnthalpyRadiationGeothermalLow.y, integratedTransfer.y
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.z, entry.volumeEnthalpyRadiationGeothermalLow.z, integratedTransfer.z
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.z, entry.volumeEnthalpyRadiationGeothermalLow.z,
        integratedRadiatedEnthalpyResidual
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.w, entry.volumeEnthalpyRadiationGeothermalLow.w, integratedTransfer.w
    );
    entry.accountingEventCount += 1.0;
    ledger[domainIndex] = entry;
}
