#pragma once

#include "post-impact-lid-deformation/schema/PostImpactLidDeformation.hpp"
#include "post-impact-relief/schema/PostImpactSurfaceContraction.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] PostImpactLidDeformation advancePostImpactLidDeformation(
    PostImpactLidDeformation previous, PostImpactSurfaceContraction sharedBank,
    const std::array<PostImpactSurfaceContraction, shearFracture::maximumCoupledShearContacts>& outerBanks,
    std::optional<double> fractureAgeSeconds, bool holdPrimaryContact);

} // namespace derivean::simulation::postImpact
