#pragma once

#include "post-impact-pressure-phase/schema/PostImpactPhaseLaw.hpp"

#include "post-impact-cooling/schema/PostImpactRadialSession.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchFrame.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactPatchSession {
    PostImpactPhaseLaw phaseLaw = PostImpactPhaseLaw::ShallowReference;
    std::optional<PostImpactRadialSession> uniform;
    PostImpactCoolingSetup setup;
    std::vector<double> initialEnthalpy;
    std::vector<mixtureRadialCooling::MixtureCoolingShell> readingShells;
    std::optional<LidBondGeometry> bondGeometry;
    CoolingStepCursor cursor;
    PostImpactPatchFrame confirmed;
    PostImpactPatchFrame trial;
    std::array<std::vector<mixtureRadialCooling::MixtureCoolingIteration>, 3> scratch;
};

} // namespace derivean::simulation::postImpact
