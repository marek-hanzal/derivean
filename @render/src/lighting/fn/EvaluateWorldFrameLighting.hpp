#pragma once

#include "lighting/type/WorldFrameLighting.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

WorldFrameLighting evaluateWorldFrameLighting(
    const engine::world::SimulationWorldState& worldState,
    const glm::vec3& shadingDirectionUnit
) noexcept;

} // namespace derivean::render::world
