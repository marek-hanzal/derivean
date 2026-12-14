#pragma once
#include "initial-equilibrium-tangent/schema/Tangent.hpp"
#include "initial-equilibrium-trial/schema/Trial.hpp"
#include "planet-motion-mesh/schema/MotionMesh.hpp"
#include <expected>
#include <span>
#include <stop_token>
#include <string>

namespace derivean::simulation::initialEquilibrium {
[[nodiscard]] std::expected<Tangent, std::string> initializeTangent(const motion::MotionMesh& mesh, const Trial& trial);
[[nodiscard]] std::expected<std::vector<double>, std::string> descentMeters(const motion::MotionMesh& mesh,
                                                                            const Trial& trial, const Tangent& tangent,
                                                                            std::stop_token cancellation);
[[nodiscard]] std::expected<void, std::string> updateTangent(const motion::MotionMesh& mesh, const Trial& before,
                                                             const Trial& after, Tangent& tangent);
} // namespace derivean::simulation::initialEquilibrium
