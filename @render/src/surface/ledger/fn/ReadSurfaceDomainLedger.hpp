#pragma once

#include "surface/ledger/type/SurfaceDomainLedgerEntry.hpp"

namespace derivean::render::simulation {

inline double readSurfaceBoundaryVolumeCubicMeters(const SurfaceDomainLedgerEntry& entry) noexcept {
    return static_cast<double>(entry.cumulativeBoundaryVolumeCubicMetersHigh) + entry.cumulativeBoundaryVolumeCubicMetersLow;
}

inline double readSurfaceBoundaryEnthalpyKelvinCubicMeters(const SurfaceDomainLedgerEntry& entry) noexcept {
    return static_cast<double>(entry.cumulativeBoundaryEnthalpyKelvinCubicMetersHigh) +
        entry.cumulativeBoundaryEnthalpyKelvinCubicMetersLow;
}

inline double readSurfaceShiftedRadiatedEnthalpyKelvinCubicMeters(const SurfaceDomainLedgerEntry& entry) noexcept {
    return static_cast<double>(entry.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersHigh) +
        entry.cumulativeShiftedRadiatedEnthalpyKelvinCubicMetersLow;
}

inline double readSurfaceShiftedGeothermalEnthalpyKelvinCubicMeters(const SurfaceDomainLedgerEntry& entry) noexcept {
    return static_cast<double>(entry.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersHigh) +
        entry.cumulativeShiftedGeothermalEnthalpyKelvinCubicMetersLow;
}

} // namespace derivean::render::simulation
