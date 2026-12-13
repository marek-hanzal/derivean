#pragma once

namespace derivean::world {
struct MaterialInventory;
}

namespace derivean::simulation::planet {

struct FaultState;

// Use the closing markers and both closing interfaces, also for a partial interval.
// Failure leaves the previous geometry untouched.
[[nodiscard]] bool publishTerrain(world::MaterialInventory& inventory, const FaultState& faults);

} // namespace derivean::simulation::planet
