#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnMantle {

struct ColumnMantleStepSummary {
    double maximumMantleVelocityMetersPerSecond = 0.0;
    double maximumBasalTractionPascals = 0.0;
    std::uint32_t helmholtzIterations = 0U;
    std::uint32_t advectionSubsteps = 0U;
};

// Decoupled 2D spherical upper-mantle poloidal convection engine.
// Solves screened Helmholtz thermal buoyancy potential on VoronoiSphereGrid, computes no-slip-lid (1/96) Ra^(2/3)
// horizontal poloidal mantle velocity v_m and Couette basal traction against overlying plate velocity, and transports
// mantle internal energy via strictly conservative finite-volume advection and mass-weighted implicit diffusion.
[[nodiscard]] std::expected<ColumnMantleStepSummary, std::string> evolveColumnMantle(
    planetColumns::PlanetColumns& columns, const time::PhysicalInterval& interval, std::stop_token cancellation = {},
    core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnMantle
