#pragma once

#include "player/locomotion/type/PlayerMovementFrame.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::engine::player {

void stepPlayerFlight(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    const PlayerMovementFrame& frame
);

} // namespace derivean::engine::player
