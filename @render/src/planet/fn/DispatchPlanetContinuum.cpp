// Cohesive planet finite-volume frame dispatch, including its validated pass order, packed uniforms, CFL-chunked atmosphere dynamics/tracer substeps, atomic slot restoration, and recorded epoch (459 lines).
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "gpu/fn/GpuCrustAgeEncoding.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/fn/BuildPlanetAtmosphereTracerUniforms.hpp"
#include "planet/fn/BuildPlanetAtmosphereUniforms.hpp"
#include "planet/fn/DispatchPlanetAtmosphereDynamics.hpp"
#include "planet/fn/DispatchPlanetAtmosphereTracer.hpp"
#include "planet/fn/PackInteriorUniformVectors.hpp"
#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "planet/type/PlanetCellUpdateUniforms.hpp"
#include "planet/type/PlanetEdgeFluxUniforms.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "time/type/SimulationClock.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <vector>

namespace derivean::render::simulation {

namespace {

constexpr std::size_t kMaximumAtmosphereDynamicsChunksPerStep = 16U;

struct ResolvedPlanetStepPasses {
    bool valid = false;
    bool edgeFluxActive = false;
    bool twoLayerMantleActive = false;
    bool continuumAdvectionActive = false;
    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool atmosphereRadiationActive = false;
    bool atmosphereEdgeFluxActive = false;
    bool atmosphereTracerEdgeFluxActive = false;
    bool atmosphereTracerLimiterActive = false;
    bool atmosphereTracerCellUpdateActive = false;
    bool atmosphereCellUpdateActive = false;
    bool radiogenicHeatingActive = false;
    bool interiorGeothermalActive = false;
    bool equilibrationActive = false;
    bool coriolisRotationActive = false;
    bool rheologyDragActive = false;
    bool differentiationActive = false;
    std::uint64_t executedPassMask = 0ULL;
};

ResolvedPlanetStepPasses resolvePlanetStepPasses(
    const derivean::simulation::pipeline::CompiledSimulationGraph& planetStepGraph
) noexcept {
    ResolvedPlanetStepPasses passes{};
    for (std::size_t passIndex = 0U; passIndex < planetStepGraph.orderedPasses.size(); ++passIndex) {
        if (planetStepGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            planetStepGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetEdgeFlux:
                passes.edgeFluxActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetMantleLateralDiffusion:
                passes.twoLayerMantleActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetContinuumAdvection:
                passes.continuumAdvectionActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeCooling:
                passes.radiativeCoolingActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetSolarInsolation:
                passes.solarInsolationActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereRadiation:
                passes.atmosphereRadiationActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiogenicHeating:
                passes.radiogenicHeatingActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetInteriorGeothermal:
                passes.interiorGeothermalActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetThermodynamicEquilibration:
                passes.equilibrationActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCoriolisRotation:
                passes.coriolisRotationActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRheologyDrag:
                passes.rheologyDragActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy:
                passes.differentiationActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereEdgeFlux:
                passes.atmosphereEdgeFluxActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereTracerEdgeFlux:
                passes.atmosphereTracerEdgeFluxActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereTracerLimiter:
                passes.atmosphereTracerLimiterActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereTracerCellUpdate:
                passes.atmosphereTracerCellUpdateActive = true;
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereCellUpdate:
                passes.atmosphereCellUpdateActive = true;
                break;
            default:
                return passes;
        }
        passes.executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
    }

    const bool enthalpyWritten =
        passes.continuumAdvectionActive || passes.radiativeCoolingActive || passes.solarInsolationActive ||
        passes.atmosphereRadiationActive || passes.interiorGeothermalActive;
    passes.valid = passes.edgeFluxActive && passes.continuumAdvectionActive && passes.rheologyDragActive &&
                   (!enthalpyWritten || passes.equilibrationActive);
    return passes;
}

void restorePreRecordPlanetResources(GpuSimulationResources& resources) noexcept {
    if (resources.protectedPreRecordPlanetBufferIndex < GpuSimulationResources::kPlanetBufferSlotCount) {
        resources.activePlanetBufferIndex = resources.protectedPreRecordPlanetBufferIndex;
    }
    if (resources.protectedPreRecordPlanetAtmosphereBufferIndex < GpuSimulationResources::kPlanetBufferSlotCount) {
        resources.activePlanetAtmosphereBufferIndex = resources.protectedPreRecordPlanetAtmosphereBufferIndex;
    }
    if (resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex < GpuSimulationResources::kPlanetBufferSlotCount) {
        resources.activePlanetAtmosphereTracerBufferIndex =
            resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex;
    }
    resources.gpuPlanetCommittedClock = resources.preRecordPlanetClock;
    resources.gpuPlanetCommittedElapsedSeconds = resources.preRecordPlanetElapsedSeconds;
    resources.gpuPlanetCommittedStepCount = resources.preRecordPlanetStepCount;
    resources.planetContinuumStepDurationSeconds = resources.preRecordPlanetContinuumStepDurationSeconds;
    resources.planetAtmosphereDynamicsSubstepDurationSeconds =
        resources.preRecordAtmosphereDynamicsSubstepDurationSeconds;
    resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond =
        resources.preRecordObservedGpuPeakAtmosphereWaveSpeedMetersPerSecond;
    resources.planetAtmospherePeakWaveSpeedTelemetryValid = false;
    resources.hasActiveAirborneOrPendingAtmosphereTracer =
        resources.preRecordHasActiveAirborneOrPendingAtmosphereTracer;
}

} // namespace

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds,
    bool& mutatedCommittedWorkingSlotsOut
) noexcept {
    mutatedCommittedWorkingSlotsOut = false;
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || stepDeltaSeconds <= 0.0) {
        return false;
    }
    if (!synchronizeProductionSimulationPlan(resources, worldState.planetConfiguration)) {
        return false;
    }
    const derivean::simulation::pipeline::CompiledSimulationGraph& planetStepGraph =
        resources.executionPlan.planetStepGraph;
    if (!planetStepGraph.isValid) {
        return false;
    }

    const ResolvedPlanetStepPasses passes = resolvePlanetStepPasses(planetStepGraph);
    if (!passes.valid) {
        return false;
    }

    derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
        resources.executionPlan.toggleState;
    resolvedToggleState.enableRadiativeCoolingToSpace = passes.radiativeCoolingActive;
    resolvedToggleState.enableSolarInsolation = passes.solarInsolationActive;
    resolvedToggleState.enablePlanetaryAtmosphere = passes.atmosphereRadiationActive;
    resolvedToggleState.enableAtmosphericDynamics =
        passes.atmosphereRadiationActive && passes.atmosphereEdgeFluxActive && passes.atmosphereCellUpdateActive;
    resolvedToggleState.enableAtmosphericTracerTransport =
        passes.atmosphereRadiationActive && passes.atmosphereTracerCellUpdateActive;
    const bool horizontalTracerAdvectionActive =
        resolvedToggleState.enableAtmosphericDynamics &&
        resolvedToggleState.enableAtmosphericTracerTransport &&
        passes.atmosphereTracerEdgeFluxActive &&
        passes.atmosphereTracerLimiterActive;
    resolvedToggleState.enableCoriolisForce = passes.coriolisRotationActive;
    resolvedToggleState.enableInteriorGeothermalHeat = passes.interiorGeothermalActive;
    resolvedToggleState.enableRadiogenicDecay = passes.radiogenicHeatingActive;
    resolvedToggleState.enableCrustalGrowth =
        passes.interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
    resolvedToggleState.enableMantleConvectionAndPlumes =
        passes.interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
    resolvedToggleState.enableTwoLayerMantleConvection =
        passes.interiorGeothermalActive && passes.twoLayerMantleActive;
    resolvedToggleState.enableDifferentiationAndIsostasy =
        passes.interiorGeothermalActive && passes.differentiationActive;

    std::vector<derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule> dynamicsChunks;
    if (resolvedToggleState.enableAtmosphericDynamics) {
        double unscheduledSeconds = stepDeltaSeconds;
        while (unscheduledSeconds > 1.0e-9) {
            if (dynamicsChunks.size() >= kMaximumAtmosphereDynamicsChunksPerStep) {
                return false;
            }
            const auto chunkSchedule =
                planPlanetAtmosphereDynamicsChunkSchedule(resources, worldState, unscheduledSeconds);
            if (chunkSchedule.substepCount == 0U ||
                chunkSchedule.scheduledDurationSeconds <= 0.0 ||
                chunkSchedule.substepDeltaSeconds > chunkSchedule.maximumSafeSubstepSeconds * (1.0 + 1.0e-12)) {
                return false;
            }
            dynamicsChunks.push_back(chunkSchedule);
            unscheduledSeconds = chunkSchedule.remainingDurationSeconds;
        }
    }

    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);

    const std::size_t chunkCount = dynamicsChunks.empty() ? 1U : dynamicsChunks.size();
    derivean::simulation::time::SimulationClock chunkStartClock = startElapsedClock;
    double maximumRealizedDynamicsSubstepSeconds = 0.0;
    const PlanetAtmosphereUniforms atmosphereUniforms =
        buildPlanetAtmosphereUniforms(worldState.planetConfiguration, resolvedToggleState);
    const PlanetAtmosphereTracerUniforms tracerUniforms =
        buildPlanetAtmosphereTracerUniforms(worldState.planetConfiguration, resolvedToggleState);

    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const double chunkSeconds = dynamicsChunks.empty()
            ? stepDeltaSeconds
            : dynamicsChunks[chunkIndex].scheduledDurationSeconds;

        // Pass A: 122,880 orthogonal Voronoi-Delaunay surface continuum edge fluxes.
        {
            SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetEdgeFluxBuffer, false};
            SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
            if (fluxPass == nullptr) {
                if (mutatedCommittedWorkingSlotsOut) {
                    restorePreRecordPlanetResources(resources);
                }
                return false;
            }
            SDL_BindGPUComputePipeline(fluxPass, resources.planetEdgeFluxPipeline);
            SDL_GPUBuffer* readOnlyBuffers[2] = {
                resources.planetEdgeBuffer,
                resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            };
            SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 2U);

            PlanetEdgeFluxUniforms edgeUniforms{};
            edgeUniforms.edgeCount = resources.planetEdgeCount;
            edgeUniforms.gravityMetersPerSecondSquared =
                static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &edgeUniforms, sizeof(edgeUniforms));
            SDL_DispatchGPUCompute(fluxPass, (resources.planetEdgeCount + 63U) / 64U, 1U, 1U);
            SDL_EndGPUComputePass(fluxPass);
        }

        const bool mantleDiffusionAppliedExternally = passes.twoLayerMantleActive
            ? dispatchPlanetMantleDiffusionChebyshevIfNeeded(
                  commandBuffer, resources, worldState.planetConfiguration, chunkSeconds
              )
            : false;

        const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
        const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, derivean::simulation::time::advanceSimulationClock(chunkStartClock, 0.5 * chunkSeconds)
        );

        // Pass B: 40,962 SCVT cell updates + 2-layer atmosphere radiation/convection + Beer-Lambert attenuation + mantle.
        {
            const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
            const std::uint32_t nextAtmosphereIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
            SDL_GPUStorageBufferReadWriteBinding cellBindings[4] = {
                SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
                SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
                SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmosphereCellStateBuffers[nextAtmosphereIndex], false},
                // Bound strictly read-only in shader (zero writes) to stay within SDL_GPU's 8-readonly slot cap (#385).
                SDL_GPUStorageBufferReadWriteBinding{
                    resources.planetAtmosphereTracerCellStateBuffers[resources.activePlanetAtmosphereTracerBufferIndex],
                    false
                },
            };
            SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 4U);
            if (cellPass == nullptr) {
                if (mutatedCommittedWorkingSlotsOut) {
                    restorePreRecordPlanetResources(resources);
                }
                return false;
            }
            SDL_BindGPUComputePipeline(cellPass, resources.planetCellUpdatePipeline);
            SDL_GPUBuffer* readOnlyBuffers[8] = {
                resources.planetTopologyBuffer,
                resources.planetEdgeBuffer,
                resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
                resources.planetEdgeFluxBuffer,
                resources.materialTableBuffer,
                resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
                resources.planetMantleDiffusionAccumulationBuffer,
                resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex],
            };
            SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 8U);

            const float solarConstant = resolvedToggleState.enableSolarInsolation
                ? static_cast<float>(midAstronomy.solarConstantWattsPerSquareMeter)
                : 0.0f;

            PlanetCellUpdateUniforms cellUniforms{};
            cellUniforms.cellCount = resources.planetCellCount;
            cellUniforms.stepDeltaSeconds = static_cast<float>(chunkSeconds);
            cellUniforms.crustAgeDurationWords = engine::gpu::packGpuCrustAgeSeconds(chunkSeconds);
            cellUniforms.gravityMetersPerSecondSquared =
                static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
            cellUniforms.minimumTurbulentDragCoefficient =
                static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
            cellUniforms.spaceBackgroundTemperatureKelvin =
                static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
            cellUniforms.radiativeCoolingEnabledFlag =
                resolvedToggleState.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
            cellUniforms.coriolisSpinAngularVelocityRadiansPerSecond = resolvedToggleState.enableCoriolisForce
                ? static_cast<float>(midAstronomy.spinAngularVelocityRadiansPerSecond)
                : 0.0f;
            cellUniforms.crustSolidusTemperatureKelvin =
                static_cast<float>(worldState.planetConfiguration.interiorConfiguration.crustSolidusTemperatureKelvin);
            cellUniforms.sunDirectionAndSolarConstant = glm::vec4{
                static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
                static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
                static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
                solarConstant,
            };
            packInteriorUniformVectors(
                worldState.planetConfiguration,
                resolvedToggleState,
                derivean::simulation::time::toTotalSeconds(chunkStartClock),
                chunkSeconds,
                cellUniforms.interiorReservoirParameters,
                cellUniforms.interiorCrustParameters,
                cellUniforms.interiorConvectionParameters,
                cellUniforms.interiorPlumeParameters,
                cellUniforms.interiorTwoLayerParameters,
                cellUniforms.interiorRayleighBenardParameters,
                cellUniforms.interiorInverseHeatCapacitySplit,
                cellUniforms.interiorRayleighPhysicsParameters,
                cellUniforms.interiorDifferentiationDensityParameters,
                cellUniforms.interiorDifferentiationRateParameters,
                cellUniforms.interiorIsostasyParameters,
                cellUniforms.interiorIsostasyBoundsParameters,
                cellUniforms.initialMantleSourceMassLow
            );
            if (mantleDiffusionAppliedExternally) {
                const std::uint32_t updatedFlags =
                    static_cast<std::uint32_t>(std::lround(cellUniforms.interiorConvectionParameters.w)) | 32U;
                cellUniforms.interiorConvectionParameters.w = static_cast<float>(updatedFlags);
            }
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 2U, &tracerUniforms, sizeof(tracerUniforms));
            SDL_DispatchGPUCompute(cellPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
            SDL_EndGPUComputePass(cellPass);
            resources.activePlanetBufferIndex = nextPlanetIndex;
            resources.activePlanetAtmosphereBufferIndex = nextAtmosphereIndex;
            mutatedCommittedWorkingSlotsOut = true;
        }

        // Pass C: CFL-safe 2-layer atmosphere wind dynamics + tracer substeps (or column-only tracer fallback).
        if (resolvedToggleState.enableAtmosphericDynamics) {
            const auto& chunkSchedule = dynamicsChunks[chunkIndex];
            if (!dispatchPlanetAtmosphereDynamicsSubsteps(
                    commandBuffer,
                    resources,
                    worldState,
                    resolvedToggleState,
                    atmosphereUniforms,
                    tracerUniforms,
                    horizontalTracerAdvectionActive,
                    chunkSchedule,
                    midAstronomy.spinAngularVelocityRadiansPerSecond,
                    chunkIndex == 0U
                )) {
                restorePreRecordPlanetResources(resources);
                return false;
            }
            maximumRealizedDynamicsSubstepSeconds =
                std::max(maximumRealizedDynamicsSubstepSeconds, chunkSchedule.substepDeltaSeconds);
        } else if (resolvedToggleState.enableAtmosphericTracerTransport) {
            if (!dispatchPlanetAtmosphereTracerColumnStep(
                    commandBuffer,
                    resources,
                    worldState,
                    resolvedToggleState,
                    atmosphereUniforms,
                    tracerUniforms,
                    chunkSeconds
                )) {
                restorePreRecordPlanetResources(resources);
                return false;
            }
        }

        chunkStartClock = derivean::simulation::time::advanceSimulationClock(chunkStartClock, chunkSeconds);
    }

    resources.executionDispatchTrace.lastPlanetStepPassMask = passes.executedPassMask;
    resources.gpuPlanetCommittedClock =
        derivean::simulation::time::advanceSimulationClock(startElapsedClock, stepDeltaSeconds);
    resources.gpuPlanetCommittedElapsedSeconds =
        derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
    resources.gpuPlanetCommittedStepCount += 1ULL;
    resources.planetContinuumStepDurationSeconds = stepDeltaSeconds;
    resources.planetAtmosphereDynamicsSubstepDurationSeconds =
        resolvedToggleState.enableAtmosphericDynamics ? maximumRealizedDynamicsSubstepSeconds : 0.0;
    resources.planetAtmospherePeakWaveSpeedTelemetryValid = resolvedToggleState.enableAtmosphericDynamics;
    return true;
}

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
    bool ignoredMutatedWorkingSlots = false;
    return dispatchPlanetContinuumStep(
        commandBuffer,
        resources,
        worldState,
        startElapsedClock,
        stepDeltaSeconds,
        ignoredMutatedWorkingSlots
    );
}

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    return dispatchPlanetContinuumStep(
        commandBuffer,
        resources,
        worldState,
        derivean::simulation::time::makeSimulationClock(startElapsedSeconds),
        stepDeltaSeconds
    );
}

} // namespace derivean::render::simulation
