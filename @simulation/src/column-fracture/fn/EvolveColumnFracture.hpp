#pragma once

#include "column-fracture/schema/ColumnFractureResult.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::simulation::columnFracture {

// Decoupled lithospheric stress and brittle fracture evolution over the Voronoi edge network.
// Reads committed thermal state (and start-of-step brittle thickness + depth-integrated thermal strain) by position
// and time, solves converged dt-independent matrix-free spherical membrane equilibrium with variational AT1 damage
// (Pham, Amor, Marigo & Maurini 2011; Bourdin et al. 2008), and updates edge/column fracture fields without modifying
// conserved mass or thermal energy.
[[nodiscard]] std::expected<ColumnFractureStepSummary, std::string> evolveColumnFracture(
    planetColumns::PlanetColumns& columns, std::span<const double> previousBrittleThicknessMeters,
    std::span<const double> previousBrittleStrainIntegralsMeters, const time::PhysicalInterval& interval,
    std::stop_token cancellation = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnFracture
