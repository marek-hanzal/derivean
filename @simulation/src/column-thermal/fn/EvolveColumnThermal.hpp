#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "sample-time/schema/PhysicalInterval.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::columnThermal {

// Decoupled 1D per-column radiative, conductive, latent-heat, radiogenic, and core-mantle thermal solver.
// Exact mass invariant (zero mass change) and exact Neumaier-verified energy closure across every interval.
// Bitwise identical across 1T and NT worker counts.
[[nodiscard]] std::expected<void, std::string> evolveColumnThermal(planetColumns::PlanetColumns& columns,
                                                                   const time::PhysicalInterval& interval,
                                                                   std::stop_token cancellation = {},
                                                                   core::WorkQueue* workQueue = nullptr);

} // namespace derivean::simulation::columnThermal
