#pragma once

#include <span>

namespace derivean::world {
struct WorldGrid;
}

namespace derivean::simulation::planet {

struct MantleFlow;
struct MantleNetwork;
struct MantleResponse;
struct MantleWorkspace;
struct SilicateColumnState;

// Resolve parts of the admitted upper flux after heat settlement. No extra
// face request or stock change. The reaction enters the next opening load.
[[nodiscard]] bool advanceUnderthrusts(const world::WorldGrid& grid, const MantleNetwork& network,
                                       const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                                       double seconds, MantleWorkspace& workspace, MantleFlow* flow);

} // namespace derivean::simulation::planet
