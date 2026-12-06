#pragma once

namespace derivean::render::simulation {

// 16-byte GPU-reduced cumulative boundary volume, enthalpy, and shifted radiative-accumulator entry per domain.
struct SurfaceDomainLedgerEntry {
    float cumulativeBoundaryVolumeCubicMeters = 0.0f;
    float cumulativeBoundaryEnthalpyKelvinCubicMeters = 0.0f;
    float cumulativeShiftedRadiatedEnthalpyKelvinCubicMeters = 0.0f;
    float accountingEventCount = 0.0f;
};

} // namespace derivean::render::simulation
