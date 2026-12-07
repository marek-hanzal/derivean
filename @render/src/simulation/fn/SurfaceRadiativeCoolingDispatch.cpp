#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"

namespace derivean::render::simulation {

void dispatchSurfaceRadiativeCoolingPassWithClock(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept {
    const auto& planetConfiguration = worldState.planetConfiguration;
    const bool applyRadiative = planetConfiguration.enableRadiativeCoolingToSpace;
    const bool applyInterior = planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat;
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0 ||
        (!applyRadiative && !applyInterior)) {
        return;
    }

    const RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
        engine::gpu::gpuSurfaceTotalCellCount, worldState, surfaceAnchor, startElapsedClock, jumpDeltaSeconds
    );

    // Pass 1: Update all 1,048,576 surface columns reading the pre-step GPU anchor interior column state.
    {
        SDL_GPUStorageBufferReadWriteBinding surfaceBinding{
            resources.surfaceCellStateBuffers[resources.activeSurfaceBufferIndex],
            false,
        };
        SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &surfaceBinding, 1U);
        SDL_BindGPUComputePipeline(jumpPass, resources.surfaceRadiativeJumpPipeline);
        SDL_GPUBuffer* readOnlyBuffers[2] = {
            resources.materialTableBuffer,
            activeSurfaceAnchorInteriorBuffer(resources),
        };
        SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, readOnlyBuffers, 2U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
        SDL_DispatchGPUCompute(jumpPass, 32U, 32U, engine::gpu::gpuSurfaceDomainCount);
        SDL_EndGPUComputePass(jumpPass);
    }

    // Pass 2: Advance the 1-cell GPU hosting interior column strictly on GPU via the shared
    // SolarInsolationCommon + InteriorThermalCommon contract (#87, #93, #112, #132).
    if (applyInterior) {
        SDL_GPUStorageBufferReadWriteBinding anchorBinding{
            activeSurfaceAnchorInteriorBuffer(resources),
            false,
        };
        SDL_GPUComputePass* anchorPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &anchorBinding, 1U);
        SDL_BindGPUComputePipeline(anchorPass, resources.surfaceAnchorInteriorStepPipeline);
        SDL_GPUBuffer* materialBuffer = resources.materialTableBuffer;
        SDL_BindGPUComputeStorageBuffers(anchorPass, 0U, &materialBuffer, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
        SDL_DispatchGPUCompute(anchorPass, 1U, 1U, 1U);
        SDL_EndGPUComputePass(anchorPass);
    }
}

} // namespace derivean::render::simulation
