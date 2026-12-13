#pragma once

#include "magma-contact/schema/MagmaContact.hpp"

#include "lava-foundation/schema/LavaFoundation.hpp"

#include <memory>
#include <span>
#include <vector>

namespace derivean::world {
struct WorldGrid;
struct Terrain;
} // namespace derivean::world

namespace derivean::simulation::planet {

struct FaultState;

// One entry per surviving profile in marker order, including closed steps.
// A positive width proves an exposed floor only. Transport through the
// intervening rock still needs the source and the mechanical response.
[[nodiscard]] bool collectMagmaContacts(const world::WorldGrid& grid, std::span<const double> heightsMeters,
                                        std::span<const double> basalDisplacementsMeters, const FaultState& faults,
                                        std::vector<MagmaContact>& contacts, const LavaFoundation& foundation = {},
                                        std::shared_ptr<const world::Terrain>* bed = nullptr);

} // namespace derivean::simulation::planet
