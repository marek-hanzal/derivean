#pragma once

#include "plane-poiseuille-flow/schema/PlanePoiseuilleInput.hpp"
#include "plane-poiseuille-flow/schema/PlanePoiseuilleResponse.hpp"

#include <optional>

namespace derivean::simulation::planePoiseuilleFlow {

// Fully developed steady Newtonian flow between fixed parallel no-slip walls, per finite width.
[[nodiscard]] std::optional<PlanePoiseuilleResponse> evaluatePlanePoiseuilleFlow(PlanePoiseuilleInput input) noexcept;

} // namespace derivean::simulation::planePoiseuilleFlow
