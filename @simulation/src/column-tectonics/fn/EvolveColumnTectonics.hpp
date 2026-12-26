#pragma once

#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::columnTectonics {

// Decoupled 2D thin-viscous-sheet plate tectonics and strictly conservative crustal recycling engine.
// Solves plate velocities over AT1-fractured lithosphere (mantle drag + GPE + slab pull), advects crust and
// lithosphere conservatively with compensating mantle return flow, emplaces mid-ocean ridge basalt at divergent
// rifts, and recycles dense oceanic basalt + differentiates buoyant felsic arc crust at convergent boundaries.
[[nodiscard]] std::expected<ColumnTectonicsStepSummary, std::string> evolveColumnTectonics(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr, ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
    bool forcePlateVelocitySolve = false, bool refreshIsostasy = true);

} // namespace derivean::simulation::columnTectonics
