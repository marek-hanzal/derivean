#pragma once

#include <memory>
#include <optional>
#include <span>

namespace derivean::world {
struct MaterialInventory;
struct Terrain;
struct WorldGrid;
} // namespace derivean::world

namespace derivean::simulation::planet {

struct FaultState;

// Both interfaces and the markers come from the same instant. An absent
// result rejects the geometry. A null pointer denotes the undeformed sphere.
[[nodiscard]] std::optional<std::shared_ptr<const world::Terrain>> reconstructTerrain(
    const world::WorldGrid& grid, std::span<const double> surfaceDisplacementsMeters,
    std::span<const double> basalDisplacementsMeters, const FaultState& faults);

// Use the closing markers and both closing interfaces, also for a partial interval.
// Failure leaves the previous geometry untouched.
[[nodiscard]] bool publishTerrain(world::MaterialInventory& inventory, const FaultState& faults);

} // namespace derivean::simulation::planet
