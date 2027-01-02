#pragma once

#include "column-flexure/schema/ColumnFlexureStepSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <cstdint>
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnFlexure {

// Evolves viscoelastic crustal + carbonate load relaxation (Beaumont 1981; Watts 2001) over `interval`, solves the SPD
// spherical thin-shell biharmonic flexure equation with submarine restoring stiffness (rho_m - f_sub * rho_w) * g and
// membrane restoring stiffness (Turcotte & Schubert 2014 Ch. 3; Turcotte et al. 1981 Eq. 11; Watts 2001 Ch. 3 Eq. 3.12;
// Burov & Diament 1995; Caldwell et al. 1976; Weissel & Karner 1989; Zhong & Gurnis 1994) for unrelaxed crustal,
// carbonate, continental ice-sheet, water, and plastic-moment-capped subduction trench loads, rejects cleanly without
// mutating state if the PCG solver fails to converge or produces non-finite values, and idempotently replaces the
// zero-mean flexural topographic departure on `columns.elevationMeters` with bitwise 1T == NT parity. Does not modify
// conserved masses or internal energies.
[[nodiscard]] std::expected<ColumnFlexureStepSummary, std::string> evolveColumnFlexure(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue = nullptr, std::span<const double> priorCommittedFlexuralDeflectionMeters = {},
    std::uint32_t maximumSolverIterationsOverride = 0U);

} // namespace derivean::simulation::columnFlexure
