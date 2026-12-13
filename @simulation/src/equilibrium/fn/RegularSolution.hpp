#pragma once

#include "equilibrium/schema/Evaluation.hpp"
#include "equilibrium/schema/SolutionMaximum.hpp"

namespace derivean::simulation::equilibrium::detail {

[[nodiscard]] SolutionMaximum regularSolution(const TernaryInteraction& interaction, Evaluation& point,
                                              const std::vector<std::size_t>& members);

} // namespace derivean::simulation::equilibrium::detail
