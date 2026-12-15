#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeCellVisualRecord in ThermalGlobeUniforms.slang.
struct alignas(16) GlobeCellVisualRecord {
    glm::vec4 colorAndScalar{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 tangentVectorAndStrength{0.0f, 0.0f, 0.0f, 0.0f};
    glm::vec4 surfaceElevationGradientAndMeters{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GlobeCellVisualRecord) == 48U);

} // namespace derivean::render::world
