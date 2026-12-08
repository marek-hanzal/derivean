#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"

#include <optional>

namespace derivean::application::ui {

struct CoolingSettlingPreviewResult {
    double elapsedSeconds;
    std::optional<simulation::coolingSettlingSphere::CoupledSphereState> state;
};

} // namespace derivean::application::ui
