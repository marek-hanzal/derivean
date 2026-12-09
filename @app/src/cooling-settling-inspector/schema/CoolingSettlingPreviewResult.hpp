#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"

#include <optional>

namespace derivean::application::ui {

struct CoolingSettlingPreviewResult {
    double elapsedSeconds;
    std::optional<simulation::coolingSettlingSphere::CoupledSphereState> state;
    std::optional<simulation::coolingSettlingSphere::CoupledSphereState> convectingState;
};

} // namespace derivean::application::ui
