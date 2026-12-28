#pragma once

#include <glm/vec2.hpp>

namespace derivean::engine::regionalLandscape {

// Spatial handoff weight and exact tangent-plane East/North gradient evaluated from a MesoscaleFocusDomain.
struct MesoscaleFocusHandoffEvaluation {
    double weight = 1.0;
    glm::dvec2 gradientEastNorth{0.0, 0.0};
};

} // namespace derivean::engine::regionalLandscape
