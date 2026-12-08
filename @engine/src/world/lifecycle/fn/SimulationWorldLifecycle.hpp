#pragma once

#include "world/type/SimulationWorldState.hpp"

namespace derivean::engine::world {

SimulationWorldState createInitialSimulationWorld(std::uint64_t randomSeed = 42ULL);

void resetSimulationWorld(SimulationWorldState& worldState);

} // namespace derivean::engine::world
