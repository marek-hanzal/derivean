#pragma once

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::application::test {

bool verifyGeothermalFluxMaximum(const engine::world::SimulationWorldState& liveWorld);

} // namespace derivean::application::test
