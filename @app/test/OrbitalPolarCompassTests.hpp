#pragma once

namespace derivean::engine::world {
struct SimulationWorldState;
}

namespace derivean::render::simulation {
class GpuSimulationEngine;
}

namespace derivean::render::world {
class WorldRenderer;
}

namespace derivean::application::test {

class OrbitalFrameCapture;

bool verifyPolarCompassSilhouettes(
    const OrbitalFrameCapture& frame,
    const render::world::WorldRenderer& renderer,
    const render::simulation::GpuSimulationEngine& simulation,
    engine::world::SimulationWorldState& world,
    int width,
    int height,
    int pixelScale
);

} // namespace derivean::application::test
