#pragma once
#include "initial-equilibrium/schema/Solution.hpp"
#include "initial-planet/schema/Parameters.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <cstddef>
#include <expected>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialEquilibrium {
// Construct the unmixed S07 inventory before any exchange.
[[nodiscard]] std::expected<Solution, std::string> solve(initialPlanet::Parameters parameters, std::size_t shellCount,
                                                         unsigned surfaceRefinements, double emptyMarginMeters,
                                                         std::stop_token cancellation = {},
                                                         const motion::GravityBatch& runBatch = {});
} // namespace derivean::simulation::initialEquilibrium
