#include "planet/fn/DispatchPlanetAtmosphereTracer.hpp"

#include "planet/fn/BuildPlanetAtmosphereDynamicsUniforms.hpp"

#include <cstdint>

namespace derivean::render::simulation {

bool dispatchPlanetAtmosphereTracerAdvectionSubstep(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SDL_GPUBuffer* stageInputAtmosphereBuffer,
    SDL_GPUBuffer* baseAtmosphereBuffer,
    SDL_GPUBuffer* stageInputTracerBuffer,
    SDL_GPUBuffer* baseTracerReadOnlyBuffer,
    SDL_GPUBuffer* stageOutputTracerBuffer,
    const PlanetAtmosphereDynamicsUniforms& dynamicsUniforms,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const PlanetAtmosphereTracerUniforms& tracerUniforms
) noexcept {
    if (commandBuffer == nullptr ||
        stageInputAtmosphereBuffer == nullptr ||
        baseAtmosphereBuffer == nullptr ||
        stageInputTracerBuffer == nullptr ||
        baseTracerReadOnlyBuffer == nullptr ||
        stageOutputTracerBuffer == nullptr ||
        resources.planetAtmosphereTracerEdgeFluxPipeline == nullptr ||
        resources.planetAtmosphereTracerLimiterPipeline == nullptr ||
        resources.planetAtmosphereTracerCellUpdatePipeline == nullptr ||
        resources.planetAtmosphereEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereTracerEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereTracerLimiterBuffer == nullptr ||
        resources.planetAtmosphereTracerStageBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        resources.planetEdgeCount == 0U) {
        return false;
    }

    const std::uint32_t edgeWorkgroupCount = (resources.planetEdgeCount + 63U) / 64U;
    const std::uint32_t cellWorkgroupCount = (resources.planetCellCount + 63U) / 64U;

    // Group 5: 122,880 SCVT conservative tracer edge fluxes sharing exact stage air mass fluxes.
    {
        SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetAtmosphereTracerEdgeFluxBuffer, false};
        SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
        if (fluxPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(fluxPass, resources.planetAtmosphereTracerEdgeFluxPipeline);
        SDL_GPUBuffer* readOnlyBuffers[4] = {
            resources.planetEdgeBuffer,
            stageInputAtmosphereBuffer,
            resources.planetAtmosphereEdgeFluxBuffer,
            stageInputTracerBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 4U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
        SDL_DispatchGPUCompute(fluxPass, edgeWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(fluxPass);
    }

    // Group 6: 40,962 SCVT Zalesak (1979) FCT cell admissibility limiters R+, R- in [0, 1].
    {
        SDL_GPUStorageBufferReadWriteBinding limiterBinding{resources.planetAtmosphereTracerLimiterBuffer, false};
        SDL_GPUComputePass* limiterPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &limiterBinding, 1U);
        if (limiterPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(limiterPass, resources.planetAtmosphereTracerLimiterPipeline);
        SDL_GPUBuffer* readOnlyBuffers[6] = {
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            stageInputAtmosphereBuffer,
            resources.planetAtmosphereEdgeFluxBuffer,
            stageInputTracerBuffer,
            resources.planetAtmosphereTracerEdgeFluxBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(limiterPass, 0U, readOnlyBuffers, 6U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
        SDL_DispatchGPUCompute(limiterPass, cellWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(limiterPass);
    }

    // Group 7: 40,962 SCVT conservative tracer cell update (SSP-RK2 stage predictor/blend, overturning, removal).
    {
        SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{stageOutputTracerBuffer, false},
            // Bound strictly read-only on SSP-RK2 Stage 2 (and unused distinct slot on Stage 1) to stay within 8 RO (#385).
            SDL_GPUStorageBufferReadWriteBinding{baseTracerReadOnlyBuffer, false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
        if (cellPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cellPass, resources.planetAtmosphereTracerCellUpdatePipeline);
        SDL_GPUBuffer* readOnlyBuffers[8] = {
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            stageInputAtmosphereBuffer,
            resources.planetAtmosphereEdgeFluxBuffer,
            stageInputTracerBuffer,
            resources.planetAtmosphereTracerEdgeFluxBuffer,
            resources.planetAtmosphereTracerLimiterBuffer,
            baseAtmosphereBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 8U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
        SDL_DispatchGPUCompute(cellPass, cellWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(cellPass);
    }

    return true;
}

bool dispatchPlanetAtmosphereTracerColumnStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const PlanetAtmosphereTracerUniforms& tracerUniforms,
    double stepDeltaSeconds
) noexcept {
    if (commandBuffer == nullptr ||
        resources.planetAtmosphereTracerCellUpdatePipeline == nullptr ||
        resources.planetAtmosphereEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereTracerEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereTracerLimiterBuffer == nullptr ||
        resources.planetAtmosphereTracerStageBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        stepDeltaSeconds <= 0.0) {
        return false;
    }

    derivean::simulation::pipeline::SimulationPlanToggleState columnOnlyToggles = activeProcessToggles;
    columnOnlyToggles.enableAtmosphericDynamics = false;
    const PlanetAtmosphereDynamicsUniforms dynamicsUniforms = buildPlanetAtmosphereDynamicsUniforms(
        resources.planetEdgeCount,
        resources.planetCellCount,
        stepDeltaSeconds,
        0.0,
        worldState.planetConfiguration,
        columnOnlyToggles
    );
    const std::uint32_t nextTracerBufferIndex = selectWritablePlanetAtmosphereTracerBufferIndex(resources);
    SDL_GPUBuffer* currentAtmosphereInputBuffer =
        resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex];
    SDL_GPUBuffer* currentTracerInputBuffer =
        resources.planetAtmosphereTracerCellStateBuffers[resources.activePlanetAtmosphereTracerBufferIndex];
    SDL_GPUBuffer* nextTracerOutputBuffer = resources.planetAtmosphereTracerCellStateBuffers[nextTracerBufferIndex];
    if (currentAtmosphereInputBuffer == nullptr ||
        currentTracerInputBuffer == nullptr ||
        nextTracerOutputBuffer == nullptr) {
        return false;
    }

    // Bind transient tracer stage buffer at unused u1 slot to prevent SRV/UAV aliasing with t4=currentTracerInput.
    SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
        SDL_GPUStorageBufferReadWriteBinding{nextTracerOutputBuffer, false},
        SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmosphereTracerStageBuffer, false},
    };
    SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
    if (cellPass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(cellPass, resources.planetAtmosphereTracerCellUpdatePipeline);
    SDL_GPUBuffer* readOnlyBuffers[8] = {
        resources.planetTopologyBuffer,
        resources.planetEdgeBuffer,
        currentAtmosphereInputBuffer,
        resources.planetAtmosphereEdgeFluxBuffer,
        currentTracerInputBuffer,
        resources.planetAtmosphereTracerEdgeFluxBuffer,
        resources.planetAtmosphereTracerLimiterBuffer,
        currentAtmosphereInputBuffer,
    };
    SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 8U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
    SDL_DispatchGPUCompute(cellPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
    SDL_EndGPUComputePass(cellPass);
    resources.activePlanetAtmosphereTracerBufferIndex = nextTracerBufferIndex;
    return true;
}

} // namespace derivean::render::simulation
