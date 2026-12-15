#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeEdgeOverlayRecord in ThermalGlobeUniforms.slang.
struct alignas(16) GlobeEdgeOverlayRecord {
    glm::vec4 colorAndWeight{0.0f, 0.0f, 0.0f, 0.0f};
};

static_assert(sizeof(GlobeEdgeOverlayRecord) == 16U);

} // namespace derivean::render::world
