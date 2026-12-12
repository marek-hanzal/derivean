#pragma once

#include "equilibrium/schema/Evaluation.hpp"
#include "equilibrium/schema/State.hpp"

#include <optional>

namespace derivean::simulation::equilibrium::detail {

[[nodiscard]] std::optional<State> assembleState(const Problem& problem, const Vector& variables,
                                                 const Evaluation& point);

} // namespace derivean::simulation::equilibrium::detail
