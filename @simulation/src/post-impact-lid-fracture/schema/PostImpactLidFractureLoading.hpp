#pragma once

#include "coupled-brittle-section/schema/CoupledBrittleSection.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactLidFractureLoading {
    coupledBrittleSection::CoupledBrittleSection section;
    std::array<double, 2> intactForcesNewtons;
};

} // namespace derivean::simulation::postImpact
