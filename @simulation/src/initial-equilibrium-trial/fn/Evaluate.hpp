#pragma once
#include "initial-equilibrium-trial/schema/Trial.hpp"
#include "initial-equilibrium-trial/schema/TrialError.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include "planet-motion/fn/EvaluateMotionGravity.hpp"
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] std::expected<Trial, TrialError> evaluate(const motion::MotionMesh& mesh, const Trial& previous,
                                                        std::span<const double> displacementMeters, double fraction,
                                                        double specificEntropyJoulesPerKilogramKelvin,
                                                        double emptyMarginMeters, std::stop_token cancellation,
                                                        const motion::GravityBatch& runBatch);
} // namespace derivean::simulation::initialEquilibrium
