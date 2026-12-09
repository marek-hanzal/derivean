#pragma once

#include <optional>

namespace derivean::application {

struct FreeSurfaceCrackThreshold {
    bool hasTension = false;
    std::optional<double> depthMeters;
    double westOffsetMeters = 0.0;
};

} // namespace derivean::application
