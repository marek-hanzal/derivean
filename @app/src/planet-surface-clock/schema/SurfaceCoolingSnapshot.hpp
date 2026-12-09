#pragma once

#include "planet-surface-clock/schema/SurfaceCoolingReadings.hpp"

#include <optional>

namespace derivean::application {

struct SurfaceCoolingSnapshot {
    double seconds;
    std::optional<SurfaceCoolingReadings> cooling;
};

} // namespace derivean::application
