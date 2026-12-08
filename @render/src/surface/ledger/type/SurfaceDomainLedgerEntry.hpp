#pragma once

namespace derivean::render::simulation {

// Two float4 blocks store the split measures, followed by the event count.
// GPU buffer copies and saved surface states move the entire entry.
struct SurfaceDomainLedgerEntry {
    float cumulativeBoundaryVolumeCubicMetersHigh = 0.0f;
    float cumulativeBoundaryEnthalpyKelvinCubicMetersHigh = 0.0f;
    float cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh = 0.0f;
    float cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersHigh = 0.0f;
    float cumulativeBoundaryVolumeCubicMetersLow = 0.0f;
    float cumulativeBoundaryEnthalpyKelvinCubicMetersLow = 0.0f;
    float cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow = 0.0f;
    float cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersLow = 0.0f;
    float accountingEventCount = 0.0f;
};
static_assert(sizeof(SurfaceDomainLedgerEntry) == 36U, "Surface domain ledger entries must match the GPU structured buffer stride");

} // namespace derivean::render::simulation
