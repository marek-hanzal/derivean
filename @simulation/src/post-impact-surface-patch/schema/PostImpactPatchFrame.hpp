#pragma once

#include "post-impact-patch-heat/schema/PatchFaceHeat.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchColumn.hpp"
#include "post-impact-surface-patch/schema/PostImpactPatchReadings.hpp"

namespace derivean::simulation::postImpact {

struct PostImpactPatchFrame {
    std::array<PostImpactPatchColumn, 3> columns;
    PatchFaceHeat integratedHeat;
    LidBondReading bond;
    std::optional<parallelBrittleBonds::ParallelBondReading> strip;
    coupledBrittleSection::CoupledBrittleReading fracture;
    bool allowSplitConvection = false;
};

} // namespace derivean::simulation::postImpact
