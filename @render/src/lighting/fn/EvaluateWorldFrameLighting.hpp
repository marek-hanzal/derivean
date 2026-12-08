#pragma once

#include "lighting/type/WorldFrameLighting.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

WorldFrameLighting evaluateWorldFrameLighting(
    const engine::world::SimulationWorldState& worldState
) noexcept;

} // namespace derivean::render::world
