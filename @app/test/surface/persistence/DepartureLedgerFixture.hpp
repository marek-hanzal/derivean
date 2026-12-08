#pragma once

#include "gpu/type/GpuSurfaceCellState.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "math/type/Vector3Double.hpp"
#include "surface/ledger/fn/ReadSurfaceDomainLedger.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <vector>

namespace derivean::engine::gpu { struct GpuSurfaceCellState; }
namespace derivean::engine::world { struct SimulationWorldState; }
namespace derivean::render::simulation { class GpuSimulationEngine; }
namespace derivean::render::device { class GraphicsDevice; }

namespace derivean::application::test::surface::persistence {

extern const std::array<simulation::math::Vector3Double, 5> distantEvictionDirections;

void submitCommandBufferAndWait(
    const render::device::GraphicsDevice& graphicsDevice, SDL_GPUCommandBuffer* commandBuffer
) noexcept;
bool verifyAllDomainsBitIdentical(
    const char* branchLabel,
    const std::vector<engine::gpu::GpuSurfaceCellState>& expectedStates,
    const std::vector<engine::gpu::GpuSurfaceCellState>& recoveredStates,
    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& expectedLedger,
    const std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& recoveredLedger
);

bool prepareEvictedPathBReturn(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& simulationWorld,
    std::vector<engine::gpu::GpuSurfaceCellState>& outDepartedSurfaceStates,
    std::array<render::simulation::SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outDepartedBoundaryLedger
);

} // namespace derivean::application::test::surface::persistence
