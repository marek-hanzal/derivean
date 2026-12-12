#pragma once

#include "equilibrium/schema/Evaluation.hpp"

namespace derivean::simulation::equilibrium::detail {

[[nodiscard]] bool equilibrate(const Problem& problem, Vector& variables, Evaluation& point);

} // namespace derivean::simulation::equilibrium::detail
