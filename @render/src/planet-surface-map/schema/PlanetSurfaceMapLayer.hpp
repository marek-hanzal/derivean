#pragma once

#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct PlanetSurfaceMapLayer {
    std::vector<double> values; // Nonfinite at unavailable samples in a partially resolved slice.
    bool partialCoverage{};
    std::vector<glm::vec4> colors;
    double displayResolution{}; // Same units as values. Does not alter observations.
    double minimum = 0.0;
    double maximum = 0.0;
    double durationSeconds = 0.0; // Positive only for a field integrated over a confirmed interval.
};

} // namespace derivean::render::world
