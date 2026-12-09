#pragma once

#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"

#include <span>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactLidDeformation> selectPostImpactLidDeformation(
    std::span<const double> insolation, std::span<const double> initialTemperature);

} // namespace derivean::simulation::postImpact
