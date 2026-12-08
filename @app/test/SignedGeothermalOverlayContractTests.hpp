#pragma once

#include <cstdint>
#include <functional>
#include <vector>

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::simulation {
class GpuSimulationEngine;
}

namespace derivean::application::test {

bool verifySignedGeothermalOverlay(
    const render::device::GraphicsDevice& graphicsDevice,
    const render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    std::uint32_t imageWidth,
    std::uint32_t imageHeight,
    const std::function<bool(std::vector<std::uint8_t>&)>& capture
);

} // namespace derivean::application::test
