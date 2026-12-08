#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "pipeline/type/SimulationPassIdentifier.hpp"
#include "thermal/fn/BuildRadiativeJumpUniforms.hpp"
#include "simulation/fn/PrepareSurfaceBufferWrites.hpp"
#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"

namespace derivean::render::simulation {

std::uint64_t dispatchSurfaceRadiativeCoolingPassWithClock(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds,
    const derivean::simulation::pipeline::CompiledSimulationGraph* explicitSurfaceGraph
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return 0ULL;
    }
    if (explicitSurfaceGraph == nullptr) {
        if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
            return 0ULL;
        }
    }
    const derivean::simulation::pipeline::CompiledSimulationGraph& surfaceThermalGraph =
        (explicitSurfaceGraph != nullptr)
            ? *explicitSurfaceGraph
            : resources.executionPlan.surfaceRadiativeJumpGraph;
    if (!surfaceThermalGraph.isValid) {
        return 0ULL;
    }

    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool interiorGeothermalActive = false;
    bool radiativeEquilibrationActive = false;
    bool anchorInteriorStepActive = false;
    bool anchorInteriorEquilibrationActive = false;
    std::uint64_t executedThermalPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < surfaceThermalGraph.orderedPasses.size(); ++passIndex) {
        if (surfaceThermalGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            surfaceThermalGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRadiativeCooling:
                radiativeCoolingActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceSolarInsolation:
                solarInsolationActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceInteriorGeothermal:
                interiorGeothermalActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration:
                radiativeEquilibrationActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceAnchorInteriorStep:
                anchorInteriorStepActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration:
                anchorInteriorEquilibrationActive = true;
                executedThermalPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                break;
        }
    }

    const bool hasSurfaceThermalWork = radiativeCoolingActive || solarInsolationActive || interiorGeothermalActive;
    if (!hasSurfaceThermalWork && !anchorInteriorStepActive) {
        if (explicitSurfaceGraph == nullptr) {
            resources.executionDispatchTrace.lastSurfaceRadiativeJumpPassMask = 0ULL;
        }
        return 0ULL;
    }
    if ((hasSurfaceThermalWork && !radiativeEquilibrationActive) ||
        (anchorInteriorStepActive && !anchorInteriorEquilibrationActive)) {
        return 0ULL;
    }
    if (!prepareSurfaceBufferWrites(commandBuffer, resources, {
            .surfaceCells = hasSurfaceThermalWork,
            .anchorInterior = anchorInteriorStepActive,
        })) {
        return 0ULL;
    }

    derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
        resources.executionPlan.toggleState;
    resolvedToggleState.enableRadiativeCoolingToSpace = radiativeCoolingActive;
    resolvedToggleState.enableSolarInsolation = solarInsolationActive;
    resolvedToggleState.enableInteriorGeothermalHeat = interiorGeothermalActive;
    resolvedToggleState.enableCrustalGrowth =
        interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
    resolvedToggleState.enableMantleConvectionAndPlumes =
        interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
    resolvedToggleState.enableTwoLayerMantleConvection =
        interiorGeothermalActive && resources.executionPlan.toggleState.enableTwoLayerMantleConvection;
    resolvedToggleState.enableDifferentiationAndIsostasy =
        interiorGeothermalActive && resources.executionPlan.toggleState.enableDifferentiationAndIsostasy;

    const RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
        engine::gpu::gpuSurfaceTotalCellCount,
        worldState,
        surfaceAnchor,
        startElapsedClock,
        jumpDeltaSeconds,
        &resolvedToggleState
    );

    // Pass 1: Update all 1,048,576 surface columns reading the pre-step GPU anchor interior column state.
    if (hasSurfaceThermalWork) {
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
    if (anchorInteriorStepActive) {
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

    if (explicitSurfaceGraph == nullptr) {
        resources.executionDispatchTrace.lastSurfaceRadiativeJumpPassMask = executedThermalPassMask;
    }
    return executedThermalPassMask;
}

} // namespace derivean::render::simulation
