#include "planet/fn/DispatchPlanetRadiativeJump.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"
#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>
#include "planet/fn/BuildPlanetAtmosphereTracerUniforms.hpp"
#include "planet/fn/BuildPlanetAtmosphereUniforms.hpp"
#include "planet/fn/BuildRadiativeJumpUniforms.hpp"

namespace derivean::render::simulation {

bool dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double jumpDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return false;
    }
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return false;
    }
    const derivean::simulation::pipeline::CompiledSimulationGraph& radiativeJumpGraph =
        resources.executionPlan.planetRadiativeJumpGraph;
    if (!radiativeJumpGraph.isValid ||
        shouldBlockMacroRadiativeJumpForActiveAtmosphereTracer(resources, resources.executionPlan.toggleState)) {
        return false;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
    bool mantleDiffusionAppliedExternally = false;
    bool twoLayerMantleActive = false;
    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool atmosphereRadiationActive = false;
    bool atmosphereTracerActive = false;
    bool radiogenicHeatingActive = false;
    bool interiorGeothermalActive = false;
    bool equilibrationActive = false;
    bool differentiationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < radiativeJumpGraph.orderedPasses.size(); ++passIndex) {
        if (radiativeJumpGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            radiativeJumpGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpMantleLateralDiffusion:
                twoLayerMantleActive = true;
                mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
                    commandBuffer, resources, worldState.planetConfiguration, jumpDeltaSeconds
                );
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeCoolingJump:
                radiativeCoolingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetSolarInsolationJump:
                solarInsolationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereRadiation:
                atmosphereRadiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer:
                atmosphereTracerActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating:
                radiogenicHeatingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetInteriorGeothermalJump:
                interiorGeothermalActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration:
                equilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeJumpDifferentiationAndIsostasy:
                differentiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                return false;
        }
    }

    const bool hasEnthalpyWritingWork =
        radiativeCoolingActive || solarInsolationActive || atmosphereRadiationActive || interiorGeothermalActive;
    const bool hasActiveJumpWork = hasEnthalpyWritingWork || radiogenicHeatingActive;
    if (hasActiveJumpWork) {
        if (hasEnthalpyWritingWork && !equilibrationActive) {
            return false;
        }
        derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
            resources.executionPlan.toggleState;
        resolvedToggleState.enableRadiativeCoolingToSpace = radiativeCoolingActive;
        resolvedToggleState.enableSolarInsolation = solarInsolationActive;
        resolvedToggleState.enablePlanetaryAtmosphere = atmosphereRadiationActive;
        resolvedToggleState.enableAtmosphericTracerTransport =
            atmosphereRadiationActive && atmosphereTracerActive;
        resolvedToggleState.enableInteriorGeothermalHeat = interiorGeothermalActive;
        resolvedToggleState.enableRadiogenicDecay = radiogenicHeatingActive;
        resolvedToggleState.enableCrustalGrowth =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
        resolvedToggleState.enableMantleConvectionAndPlumes =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
        resolvedToggleState.enableTwoLayerMantleConvection = interiorGeothermalActive && twoLayerMantleActive;
        resolvedToggleState.enableDifferentiationAndIsostasy = interiorGeothermalActive && differentiationActive;
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        const std::uint32_t nextAtmosphereIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
        const std::uint32_t nextTracerIndex = selectWritablePlanetAtmosphereTracerBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding planetBindings[4] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmosphereCellStateBuffers[nextAtmosphereIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmosphereTracerCellStateBuffers[nextTracerIndex], false},
        };
        SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, planetBindings, 4U);
        if (jumpPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(jumpPass, resources.planetRadiativeJumpPipeline);
        SDL_GPUBuffer* readOnlyBuffers[8] = {
            resources.materialTableBuffer,
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleDiffusionAccumulationBuffer,
            resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex],
            resources.planetAtmosphereTracerCellStateBuffers[resources.activePlanetAtmosphereTracerBufferIndex],
        };
        SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, readOnlyBuffers, 8U);

        RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
            resources.planetCellCount,
            worldState,
            startElapsedClock,
            jumpDeltaSeconds,
            resolvedToggleState
        );
        if (mantleDiffusionAppliedExternally) {
            const std::uint32_t updatedFlags =
                static_cast<std::uint32_t>(std::lround(jumpUniforms.interiorConvectionParameters.w)) | 32U;
            jumpUniforms.interiorConvectionParameters.w = static_cast<float>(updatedFlags);
        }
        const PlanetAtmosphereUniforms atmosphereUniforms =
            buildPlanetAtmosphereUniforms(worldState.planetConfiguration, resolvedToggleState);
        const PlanetAtmosphereTracerUniforms tracerUniforms =
            buildPlanetAtmosphereTracerUniforms(worldState.planetConfiguration, resolvedToggleState);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
        SDL_DispatchGPUCompute(jumpPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(jumpPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
        resources.activePlanetAtmosphereBufferIndex = nextAtmosphereIndex;
        resources.activePlanetAtmosphereTracerBufferIndex = nextTracerIndex;
    }
    resources.executionDispatchTrace.lastPlanetRadiativeJumpPassMask = executedPassMask;
    resources.gpuPlanetCommittedClock =
        derivean::simulation::time::advanceSimulationClock(startElapsedClock, jumpDeltaSeconds);
    resources.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
    resources.gpuPlanetCommittedStepCount += 1ULL;
    resources.planetContinuumStepDurationSeconds = 0.0;
    resources.planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
    resources.planetAtmospherePeakWaveSpeedTelemetryValid = false;
    return true;
}

bool dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    return dispatchPlanetRadiativeCoolingPass(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        jumpDeltaSeconds
    );
}

} // namespace derivean::render::simulation
