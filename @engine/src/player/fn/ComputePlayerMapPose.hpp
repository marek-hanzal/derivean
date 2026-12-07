#pragma once

#include "player/type/PlayerMapPose.hpp"

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::engine::player {

PlayerMapPose computePlayerMapPose(const world::SimulationWorldState& worldState) noexcept;

} // namespace derivean::engine::player
