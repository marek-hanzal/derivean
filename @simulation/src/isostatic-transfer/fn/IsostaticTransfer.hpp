#pragma once

#include "free-surface/fn/FreeSurface.hpp"
#include "isostasy/fn/ReferenceIsostasy.hpp"
#include "mantle-transport/schema/MantleWorkspace.hpp"
#include "thermal-evolution/schema/SilicateColumnState.hpp"

namespace derivean::simulation::planet {

// Signed lateral mass is positive from first to second. A solver without
// a plate section describes two distinct, mobile material interfaces.
[[nodiscard]] bool requestReliefTransfer(const world::WorldGrid& grid, const MantleNetwork& network,
                                         const SilicateColumnState& columns, std::span<const MantleResponse> responses,
                                         double seconds, MantleWorkspace& workspace);

} // namespace derivean::simulation::planet
