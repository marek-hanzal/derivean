#pragma once

#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-relief/schema/PostImpactSurfaceContraction.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] PostImpactLidDeformation advancePostImpactLidDeformation(PostImpactLidDeformation previous,
    PostImpactSurfaceContraction first, PostImpactSurfaceContraction second, double ageSeconds) noexcept;

} // namespace derivean::simulation::postImpact
