#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::gpu { struct GpuSurfaceCellState; }
namespace derivean::engine::voxel { struct SurfaceAnchor; }
namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::device { class GraphicsDevice; }
namespace derivean::render::simulation {
struct GpuSimulationResources;
struct SurfaceRegionPersistenceState;
}

namespace derivean::application::test::replay_contract {

bool anchorsMatchExactly(
    const engine::voxel::SurfaceAnchor& leftAnchor,
    const engine::voxel::SurfaceAnchor& rightAnchor
) noexcept;

bool dispatchSubmitAndHarvestProbe(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationResources& targetResources,
    render::simulation::SurfaceRegionPersistenceState& targetPersistence,
    engine::world::SimulationWorldState& targetWorld,
    double stepDeltaSeconds,
    const glm::vec3& probeRayOriginMeters,
    const glm::vec3& probeRayDirectionUnit,
    bool& outIncludedProbe
);

bool prepareSteppedInteriorWorld(
    const render::device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& targetWorld,
    render::simulation::GpuSimulationResources& targetResources,
    render::simulation::SurfaceRegionPersistenceState& targetPersistence,
    std::vector<engine::gpu::GpuSurfaceCellState>& initialCellsOut
);

inline constexpr glm::vec3 steppedInteriorProbeOriginMeters{0.0f, 20.0f, 0.0f};
inline constexpr glm::vec3 steppedInteriorProbeDirectionUnit{0.0f, -1.0f, 0.0f};

} // namespace derivean::application::test::replay_contract
