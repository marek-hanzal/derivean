#pragma once

namespace derivean::engine::gpu { struct GpuSurfaceProbeResult; }
namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }

namespace derivean::application::test::player_contract::buoyancy {

bool verifyLiquidFootprintSwimming(
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine,
    const engine::gpu::GpuSurfaceProbeResult& probe
);

}

namespace derivean::application::test::player_contract::contact {

bool verifyCliffAndTargetBinding(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine
);

}

namespace derivean::application::test::player_contract::probe {

bool verifyFootprintReadbackCadence(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& gpuWorld,
    render::simulation::GpuSimulationEngine& simulationEngine
);

}
