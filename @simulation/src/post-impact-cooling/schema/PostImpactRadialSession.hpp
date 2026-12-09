#pragma once

#include "cooling-schedule/schema/CoolingStepCursor.hpp"
#include "mixture-radial-cooling/schema/MixtureCoolingIteration.hpp"
#include "post-impact-cooling/schema/MantleConvection.hpp"
#include "post-impact-cooling/schema/PostImpactCoolingSetup.hpp"
#include "post-impact-cooling/schema/PostImpactRadialFrame.hpp"
#include "post-impact-lid-bond/schema/LidBondGeometry.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

struct PostImpactRadialSession {
    PostImpactCoolingSetup setup;
    double emissivity;
    MantleConvection convection;
    std::optional<LidBondGeometry> bondGeometry;
    CoolingStepCursor cursor;
    PostImpactRadialFrame confirmed;
    PostImpactRadialFrame trial;
    std::vector<mixtureRadialCooling::MixtureCoolingIteration> scratch;
};

} // namespace derivean::simulation::postImpact
