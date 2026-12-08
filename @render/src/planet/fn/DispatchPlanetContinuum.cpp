// Cohesive planet finite-volume frame dispatch, including its validated pass order, packed uniforms, atmosphere dynamics substeps, and recorded epoch (313 lines).
#include "planet/fn/DispatchPlanetContinuum.hpp"
#include "gpu/fn/GpuCrustAgeEncoding.hpp"

#include "planet/fn/RecordPlanetWriteEpoch.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/mantle/fn/PlanetMantleDiffusionDispatch.hpp"
#include "frame/fn/SimulationExecutionPlanDispatch.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>
#include "planet/fn/BuildPlanetAtmosphereUniforms.hpp"
#include "planet/fn/DispatchPlanetAtmosphereDynamics.hpp"
#include "planet/fn/PackInteriorUniformVectors.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "time/type/SimulationClock.hpp"
#include "planet/type/PlanetAtmosphereUniforms.hpp"
#include "planet/type/PlanetCellUpdateUniforms.hpp"
#include "planet/type/PlanetEdgeFluxUniforms.hpp"

namespace derivean::render::simulation {

bool dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::time::SimulationClock& startElapsedClock,
    double stepDeltaSeconds
) noexcept {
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
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);

    bool edgeFluxDispatched = false;
    bool mantleDiffusionAppliedExternally = false;
    bool twoLayerMantleActive = false;
    bool continuumAdvectionActive = false;
    bool radiativeCoolingActive = false;
    bool solarInsolationActive = false;
    bool atmosphereRadiationActive = false;
    bool atmosphereEdgeFluxActive = false;
    bool atmosphereCellUpdateActive = false;
    bool radiogenicHeatingActive = false;
    bool interiorGeothermalActive = false;
    bool equilibrationActive = false;
    bool coriolisRotationActive = false;
    bool rheologyDragActive = false;
    bool differentiationActive = false;
    std::uint64_t executedPassMask = 0ULL;

    for (std::size_t passIndex = 0U; passIndex < planetStepGraph.orderedPasses.size(); ++passIndex) {
        if (planetStepGraph.activeDispatchFlags[passIndex] == 0U) {
            continue;
        }
        const derivean::simulation::pipeline::SimulationPassIdentifier passIdentifier =
            planetStepGraph.orderedPasses[passIndex].passIdentifier;
        switch (passIdentifier) {
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetEdgeFlux: {
                // Pass A: 122,880 orthogonal Voronoi-Delaunay surface continuum edge fluxes.
                SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetEdgeFluxBuffer, false};
                SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
                if (fluxPass == nullptr) {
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
                edgeFluxDispatched = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            }
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetMantleLateralDiffusion:
                twoLayerMantleActive = true;
                mantleDiffusionAppliedExternally = dispatchPlanetMantleDiffusionChebyshevIfNeeded(
                    commandBuffer, resources, worldState.planetConfiguration, stepDeltaSeconds
                );
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetContinuumAdvection:
                continuumAdvectionActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiativeCooling:
                radiativeCoolingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetSolarInsolation:
                solarInsolationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereRadiation:
                atmosphereRadiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRadiogenicHeating:
                radiogenicHeatingActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetInteriorGeothermal:
                interiorGeothermalActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetThermodynamicEquilibration:
                equilibrationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCoriolisRotation:
                coriolisRotationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetRheologyDrag:
                rheologyDragActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy:
                differentiationActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereEdgeFlux:
                atmosphereEdgeFluxActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            case derivean::simulation::pipeline::SimulationPassIdentifier::PlanetAtmosphereCellUpdate:
                atmosphereCellUpdateActive = true;
                executedPassMask |= derivean::simulation::pipeline::simulationPassIdentifierBit(passIdentifier);
                break;
            default:
                return false;
        }
    }

    const bool enthalpyWritten =
        continuumAdvectionActive || radiativeCoolingActive || solarInsolationActive ||
        atmosphereRadiationActive || interiorGeothermalActive;
    if (!edgeFluxDispatched || !continuumAdvectionActive || !rheologyDragActive ||
        (enthalpyWritten && !equilibrationActive)) {
        return false;
    }

    // Pass B: 40,962 SCVT cell updates + 2-layer atmosphere + 2-layer Rayleigh-Benard mantle convection + rheology + cooling,
    // with all process toggles derived strictly from the validated compiled PlanetStep graph.
    {
        const std::uint32_t nextPlanetIndex = selectWritablePlanetBufferIndex(resources);
        const std::uint32_t nextAtmosphereIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
        SDL_GPUStorageBufferReadWriteBinding cellBindings[3] = {
            SDL_GPUStorageBufferReadWriteBinding{resources.planetCellStateBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetMantleLayerBuffers[nextPlanetIndex], false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmosphereCellStateBuffers[nextAtmosphereIndex], false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 3U);
        if (cellPass == nullptr) {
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

        derivean::simulation::pipeline::SimulationPlanToggleState resolvedToggleState =
            resources.executionPlan.toggleState;
        resolvedToggleState.enableRadiativeCoolingToSpace = radiativeCoolingActive;
        resolvedToggleState.enableSolarInsolation = solarInsolationActive;
        resolvedToggleState.enablePlanetaryAtmosphere = atmosphereRadiationActive;
        resolvedToggleState.enableAtmosphericDynamics =
            atmosphereRadiationActive && atmosphereEdgeFluxActive && atmosphereCellUpdateActive;
        resolvedToggleState.enableCoriolisForce = coriolisRotationActive;
        resolvedToggleState.enableInteriorGeothermalHeat = interiorGeothermalActive;
        resolvedToggleState.enableRadiogenicDecay = radiogenicHeatingActive;
        resolvedToggleState.enableCrustalGrowth =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableCrustalGrowth;
        resolvedToggleState.enableMantleConvectionAndPlumes =
            interiorGeothermalActive && resources.executionPlan.toggleState.enableMantleConvectionAndPlumes;
        resolvedToggleState.enableTwoLayerMantleConvection = interiorGeothermalActive && twoLayerMantleActive;
        resolvedToggleState.enableDifferentiationAndIsostasy = interiorGeothermalActive && differentiationActive;

        const auto& orbitConfiguration = worldState.planetConfiguration.astronomyConfiguration;
        const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            orbitConfiguration, derivean::simulation::time::advanceSimulationClock(startElapsedClock, 0.5 * stepDeltaSeconds)
        );
        const float solarConstant =
            resolvedToggleState.enableSolarInsolation
                ? static_cast<float>(midAstronomy.solarConstantWattsPerSquareMeter)
                : 0.0f;

        PlanetCellUpdateUniforms cellUniforms{};
        cellUniforms.cellCount = resources.planetCellCount;
        cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
        cellUniforms.crustAgeDurationWords = engine::gpu::packGpuCrustAgeSeconds(stepDeltaSeconds);
        cellUniforms.gravityMetersPerSecondSquared =
            static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
        cellUniforms.minimumTurbulentDragCoefficient =
            static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
        cellUniforms.spaceBackgroundTemperatureKelvin =
            static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
        cellUniforms.radiativeCoolingEnabledFlag =
            resolvedToggleState.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
        cellUniforms.coriolisSpinAngularVelocityRadiansPerSecond =
            resolvedToggleState.enableCoriolisForce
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
            derivean::simulation::time::toTotalSeconds(startElapsedClock),
            stepDeltaSeconds,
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
        const PlanetAtmosphereUniforms atmosphereUniforms =
            buildPlanetAtmosphereUniforms(worldState.planetConfiguration, resolvedToggleState);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_DispatchGPUCompute(cellPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(cellPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
        resources.activePlanetAtmosphereBufferIndex = nextAtmosphereIndex;

        if (resolvedToggleState.enableAtmosphericDynamics) {
            if (!dispatchPlanetAtmosphereDynamicsSubsteps(
                    commandBuffer,
                    resources,
                    worldState,
                    resolvedToggleState,
                    atmosphereUniforms,
                    stepDeltaSeconds,
                    midAstronomy.spinAngularVelocityRadiansPerSecond
                )) {
                return false;
            }
        } else {
            resources.planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
        }

        resources.executionDispatchTrace.lastPlanetStepPassMask = executedPassMask;
        resources.gpuPlanetCommittedClock =
            derivean::simulation::time::advanceSimulationClock(startElapsedClock, stepDeltaSeconds);
        resources.gpuPlanetCommittedElapsedSeconds =
            derivean::simulation::time::toTotalSeconds(resources.gpuPlanetCommittedClock);
        resources.gpuPlanetCommittedStepCount += 1ULL;
        resources.planetContinuumStepDurationSeconds = stepDeltaSeconds;
    }
    return true;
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
