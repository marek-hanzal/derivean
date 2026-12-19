#pragma once

#include "column-flexure/schema/ColumnFlexureStepSummary.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::columnFlexure {

// Evolves viscoelastic crustal load relaxation (Beaumont 1981; Watts 2001) over `interval`, solves the SPD spherical
// thin-plate biharmonic flexure equation (Turcotte & Schubert 2014 Ch. 3; Burov & Diament 1995; Caldwell et al. 1976;
// Weissel & Karner 1989; Zhong & Gurnis 1994) for unrelaxed orogenic/rift loads and active subduction trenches, and
// applies the zero-mean flexural topographic departure onto `columns.elevationMeters` with bitwise 1T == NT parity.
// Does not modify conserved masses or internal energies.
[[nodiscard]] std::expected<ColumnFlexureStepSummary, std::string> evolveColumnFlexure(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation,
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnFlexure
