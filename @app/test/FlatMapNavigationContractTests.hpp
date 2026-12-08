#pragma once

namespace derivean::engine::world {
struct SimulationWorldState;
}
namespace derivean::render::device {
class GraphicsDevice;
}
namespace derivean::render::simulation {
class GpuSimulationEngine;
}
namespace derivean::render::world {
class WorldRenderer;
}

namespace derivean::application::test {

bool verifyFlatMapNavigation(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::simulation::GpuSimulationEngine& simulation,
    const render::world::WorldRenderer& renderer,
    engine::world::SimulationWorldState& world
);

} // namespace derivean::application::test
