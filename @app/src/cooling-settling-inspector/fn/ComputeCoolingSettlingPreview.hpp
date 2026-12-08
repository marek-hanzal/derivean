#pragma once

#include "cooling-settling-sphere/schema/CoupledSphereState.hpp"

#include <optional>
#include <stop_token>

namespace derivean::application::ui {

[[nodiscard]] std::optional<simulation::coolingSettlingSphere::CoupledSphereState> computeCoolingSettlingPreview(
    double elapsedSeconds, std::stop_token stop = {}
);

} // namespace derivean::application::ui
