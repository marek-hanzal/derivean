#pragma once

#include "player/type/PlayerLocomotionCommand.hpp"
#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::player {

// Advances physical player Walk (gravity, jump, step-up, cliff capsule collision, fluid drag/drift)
// or Fly (3D look-vector flight, altitude-scaled Ctrl turbo boost, floor collision) and smooth Z zoom (#110).
void stepPlayerLocomotion(
    world::SimulationWorldState& worldState,
    const PlayerLocomotionCommand& command,
    double frameDeltaSeconds
);

} // namespace derivean::engine::player
