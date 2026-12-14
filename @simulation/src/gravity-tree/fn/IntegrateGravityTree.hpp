#pragma once
#include "gravity-tree/schema/GravityStatistics.hpp"
#include "gravity/fn/IntegrateGravity.hpp"

namespace derivean::simulation::gravity {
enum class GravityMethod { Direct, Automatic };

// Internal solver selection. Statistics are reset on entry and count completed interactions.
[[nodiscard]] std::expected<GravityMechanics, std::string> integrateGravityTree(const GravityView& field,
                                                                                GravityMethod method,
                                                                                GravityStatistics& statistics);
} // namespace derivean::simulation::gravity
