#pragma once

namespace derivean::simulation::planet {

struct MantleFlow;
struct MantleNetwork;
struct MantleWorkspace;

// Apply the admitted face masses once. Only the energy on opposing lateral
// faces can differ from uniform withdrawal. Discard the proposal on failure.
[[nodiscard]] bool transportCounterflowHeat(const MantleNetwork& network, MantleWorkspace& workspace, MantleFlow* flow);

} // namespace derivean::simulation::planet
