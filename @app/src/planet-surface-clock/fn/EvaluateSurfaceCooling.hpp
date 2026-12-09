#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"
#include "planet-surface-clock/schema/SurfaceCoolingRequest.hpp"

#include <optional>

namespace derivean::application {

[[nodiscard]] std::optional<SurfaceCoolingReadings> evaluateSurfaceCooling(SurfaceCoolingRequest request);

} // namespace derivean::application
