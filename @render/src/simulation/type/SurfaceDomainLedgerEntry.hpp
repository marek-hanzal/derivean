#pragma once

namespace derivean::render::simulation {

// The first float4 stores the high parts and event count. The second stores the retained low parts.
// GPU buffer copies and saved surface states move both blocks together.
struct SurfaceDomainLedgerEntry {
    float cumulativeBoundaryVolumeCubicMetersHigh = 0.0f;
    float cumulativeBoundaryEnthalpyKelvinCubicMetersHigh = 0.0f;
    float cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh = 0.0f;
    float accountingEventCount = 0.0f;
    float cumulativeBoundaryVolumeCubicMetersLow = 0.0f;
    float cumulativeBoundaryEnthalpyKelvinCubicMetersLow = 0.0f;
    float cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow = 0.0f;
    float reserved = 0.0f;
};
static_assert(sizeof(SurfaceDomainLedgerEntry) == 32U, "Surface domain ledger entries must match the two GPU float4 blocks");

} // namespace derivean::render::simulation
