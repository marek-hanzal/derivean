#pragma once

#include <glm/vec4.hpp>

namespace derivean::render::world {

// Matches GlobeVoronoiCellRecord in ThermalGlobeUniforms.slang.
struct alignas(16) GlobeVoronoiCellRecord {
    glm::vec4 directionAndAngularRadius{0.0f, 1.0f, 0.0f, 0.0f};
    glm::uvec4 neighborCellsLow{0U, 0U, 0U, 0U};
    glm::uvec4 neighborCellsHighAndCount{0U, 0U, 0U, 0U};
    glm::uvec4 incidentEdgesLow{0U, 0U, 0U, 0U};
    glm::uvec4 incidentEdgesHigh{0U, 0U, 0U, 0U};
};

static_assert(sizeof(GlobeVoronoiCellRecord) == 80U);

} // namespace derivean::render::world
