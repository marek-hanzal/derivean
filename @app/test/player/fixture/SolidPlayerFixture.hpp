#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::gpu { struct GpuSurfaceCellState; }
namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation { class GpuSimulationEngine; }

namespace derivean::application::test::player_contract {

struct SolidPlayerFixture {
    const render::device::GraphicsDevice& graphicsDevice;
    engine::world::SimulationWorldState& world;
    render::simulation::GpuSimulationEngine& simulation;
    std::vector<engine::gpu::GpuSurfaceCellState>& solidStates;
    float eyeHeightMeters;
};

void setFlatSolidDomainZero(
    const SolidPlayerFixture& fixture, float (*bedrockElevationAt)(float eastMeters, float northMeters)
);
void dispatchBlockingSolidProbe(const SolidPlayerFixture& fixture);
void dispatchBlockingSolidProbe(
    const SolidPlayerFixture& fixture, const glm::vec3& origin, const glm::vec3& direction
);

namespace contact {

bool verifyCliffAndCornerContact(const SolidPlayerFixture& fixture);
bool verifyHighSpeedCliffContact(const SolidPlayerFixture& fixture);
bool verifyThinCliffSweep(const SolidPlayerFixture& fixture);

}

namespace teleport {

bool verifyTeleportDistanceAndRay(const SolidPlayerFixture& fixture);
bool verifyTurningTeleport(const SolidPlayerFixture& fixture);
bool verifyTeleportReanchor(const SolidPlayerFixture& fixture);

}

namespace probe {

bool verifyStaleAnchorProbe(const SolidPlayerFixture& fixture);
bool verifyFullRingAnchorProbe(const SolidPlayerFixture& fixture);

}

} // namespace derivean::application::test::player_contract
