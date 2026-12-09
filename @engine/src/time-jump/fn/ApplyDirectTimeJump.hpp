#pragma once

#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

// Use for scenes whose entire physical state can be evaluated directly at the target age.
void applyDirectTimeJump(SimulationWorldState& worldState) noexcept;

} // namespace derivean::engine::world
