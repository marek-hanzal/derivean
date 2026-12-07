#pragma once

#include "simulation/type/SurfaceDomainLedgerEntry.hpp"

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

} // namespace derivean::render::simulation
