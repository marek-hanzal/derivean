#pragma once

#include "thrust-drive/schema/ThrustDrive.hpp"

#include <span>
#include <vector>

namespace derivean::world {
struct WorldGrid;
}

namespace derivean::simulation::planet {

struct MantleNetwork;
struct MantleResponse;
struct MantleWorkspace;

// After joint settlement and heat transport, before replacing the opening columns.
// Reuses the plate rate and motion buffers. An invalid interval leaves no candidates.
[[nodiscard]] bool thrustDrives(const world::WorldGrid& grid, const MantleNetwork& network,
                                std::span<const MantleResponse> responses, double seconds, MantleWorkspace& workspace,
                                std::vector<ThrustDrive>& drives);

} // namespace derivean::simulation::planet
