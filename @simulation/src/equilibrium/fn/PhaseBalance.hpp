#pragma once

#include "equilibrium/schema/Evaluation.hpp"

namespace derivean::simulation::equilibrium::detail {

[[nodiscard]] bool evaluate(const Problem& problem, const Vector& variables, Evaluation& point, bool differentiate);

} // namespace derivean::simulation::equilibrium::detail
