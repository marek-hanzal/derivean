#pragma once

namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }

namespace derivean::application::test::player_contract {

struct PlayerWaveFixture {
    const render::device::GraphicsDevice& graphicsDevice;
    engine::world::SimulationWorldState& world;
    render::simulation::GpuSimulationEngine& simulation;
    float eyeHeightMeters;
    float planetReferenceDepthMeters;
    float magmaMaterialSlot;
    float waterMaterialSlot;
};

void dispatchBlockingWaveProbe(const PlayerWaveFixture& fixture, double simulationDeltaSeconds);

} // namespace derivean::application::test::player_contract
