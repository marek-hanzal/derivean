#pragma once
#include "time/schema/SimulationClock.hpp"
#include "world-material/schema/MaterialInventory.hpp"

namespace derivean::simulation::planet {

// Numerical continuation for the one unfinished physical interval. Never follows an older origin.
struct FlowOrigin {
    time::SimulationClock clock{};
    std::shared_ptr<const world::MaterialInventory> inventory;
    double mechanicalChangeJoules{};
    double gasBoundaryWorkJoules{};
    bool evolved{};
};
} // namespace derivean::simulation::planet
