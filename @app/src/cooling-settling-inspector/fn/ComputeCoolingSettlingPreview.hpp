#pragma once

#include "cooling-settling-inspector/schema/CoolingSettlingPreviewResult.hpp"

#include <stop_token>

namespace derivean::application::ui {

[[nodiscard]] std::optional<simulation::coolingSettlingSphere::CoupledSphereState> computeCoolingSettlingPreview(
    double elapsedSeconds, std::stop_token stop = {}
);

[[nodiscard]] CoolingSettlingPreviewResult computeCoolingSettlingPreviewResult(
    double elapsedSeconds, bool compareConvection, std::stop_token stop = {}
);

} // namespace derivean::application::ui
