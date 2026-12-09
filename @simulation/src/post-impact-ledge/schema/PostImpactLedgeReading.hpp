#pragma once

#include "vertical-drop/schema/VerticalDropReading.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

struct PostImpactLedgeReading {
    bool solid = false;
    std::optional<verticalDrop::VerticalDropReading> fall;
};

} // namespace derivean::simulation::postImpact
