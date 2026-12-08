#pragma once

#include "simulation/DoubleSingleCommon.slang"

// Matches the two float4 blocks and trailing event count in SurfaceDomainLedgerEntry.hpp.
struct SurfaceDomainLedgerEntry {
    float4 volumeEnthalpyRadiationGeothermalHigh;
    float4 volumeEnthalpyRadiationGeothermalLow;
    float accountingEventCount;
};

void addSurfaceLedgerMeasure(inout float highPart, inout float lowPart, float increment) {
    if (increment != 0.0) {
        addDoubleSingleFastMathSafe(highPart, lowPart, increment);
    }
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
    float3 integratedEnthalpyResiduals = float3(0.0)
) {
    SurfaceDomainLedgerEntry entry = ledger[domainIndex];
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.x, entry.volumeEnthalpyRadiationGeothermalLow.x, integratedTransfer.x
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.y, entry.volumeEnthalpyRadiationGeothermalLow.y, integratedTransfer.y
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.y, entry.volumeEnthalpyRadiationGeothermalLow.y,
        integratedEnthalpyResiduals.x
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.z, entry.volumeEnthalpyRadiationGeothermalLow.z, integratedTransfer.z
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.z, entry.volumeEnthalpyRadiationGeothermalLow.z,
        integratedEnthalpyResiduals.y
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.w, entry.volumeEnthalpyRadiationGeothermalLow.w, integratedTransfer.w
    );
    addSurfaceLedgerMeasure(
        entry.volumeEnthalpyRadiationGeothermalHigh.w, entry.volumeEnthalpyRadiationGeothermalLow.w,
        integratedEnthalpyResiduals.z
    );
    entry.accountingEventCount += 1.0;
    ledger[domainIndex] = entry;
}
