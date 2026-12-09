#pragma once

#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-lid-transport/schema/PostImpactLidTransport.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactLidTransport> readPostImpactLidTransport(
    const PostImpactLidDeformation& lid);

} // namespace derivean::simulation::postImpact
