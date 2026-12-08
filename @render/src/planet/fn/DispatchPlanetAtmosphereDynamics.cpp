#include "planet/fn/DispatchPlanetAtmosphereDynamics.hpp"

#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/fn/BuildPlanetAtmosphereDynamicsUniforms.hpp"
#include "planet/fn/DispatchPlanetAtmosphereTracer.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::simulation {

namespace {

struct AtmosphereDynamicsStageBuffers {
    SDL_GPUBuffer* activePlanetCell = nullptr;
    SDL_GPUBuffer* stageInputAtmosphere = nullptr;
    SDL_GPUBuffer* baseAtmosphere = nullptr;
    SDL_GPUBuffer* stageOutputAtmosphere = nullptr;
    SDL_GPUBuffer* stageInputTracer = nullptr;
    SDL_GPUBuffer* baseTracerReadOnly = nullptr;
    SDL_GPUBuffer* stageOutputTracer = nullptr;
};

double resolveReferenceAtmosphereDynamicsTemperatureKelvin(
    const GpuSimulationResources& resources, const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto& planetConfiguration = worldState.planetConfiguration;
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    double referenceTemperature = std::max({
        atmosphereConfiguration.initialLowerLayerTemperatureKelvin,
        atmosphereConfiguration.initialUpperLayerTemperatureKelvin,
        resources.cachedAtmosphereDynamicsSpeedBound.referenceTemperatureKelvin,
        std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0),
    });
    if (!resources.pendingFrameSubmission.recordedPlanetReset) {
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        referenceTemperature = std::max({
            referenceTemperature, diagnostics.meanLowerAtmosphereTemperatureKelvin,
            diagnostics.meanUpperAtmosphereTemperatureKelvin,
        });
        const bool surfaceThermallyCoupled =
            atmosphereConfiguration.sensibleHeatTransferCoefficient > 0.0 ||
            planetConfiguration.enableRadiativeCoolingToSpace ||
            planetConfiguration.astronomyConfiguration.enableSolarInsolation;
        if (surfaceThermallyCoupled) {
            referenceTemperature = std::max({
                referenceTemperature, planetConfiguration.initialMeanTemperatureKelvin,
                diagnostics.maximumTemperatureKelvin,
            });
        }
    }
    return referenceTemperature;
}

double resolveRequiredAtmosphereDynamicsWindAllowanceMetersPerSecond(
    const GpuSimulationResources& resources, const engine::world::SimulationWorldState& worldState,
    double referenceTemperatureKelvin
) noexcept {
    const auto& atmosphereConfiguration = worldState.planetConfiguration.atmosphereConfiguration;
    const double configuredAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);
    if (resources.pendingFrameSubmission.recordedPlanetReset) {
        return std::max(
            configuredAllowance, resources.cachedAtmosphereDynamicsSpeedBound.requiredWindSpeedAllowanceMetersPerSecond
        );
    }
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double diagnosticMaximumWind = std::max({
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond, 0.0,
    });
    const double diagnosticWindAllowance = (diagnosticMaximumWind > 0.0)
        ? (1.25 * diagnosticMaximumWind + configuredAllowance)
        : configuredAllowance;
    const double acousticSpeed = derivean::simulation::planet::computeAtmosphereAcousticWaveSpeedMetersPerSecond(
        atmosphereConfiguration, referenceTemperatureKelvin
    );
    const double gpuPeakWindEstimate =
        std::max(0.0, resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond - acousticSpeed);
    const double gpuPeakWindAllowance =
        (gpuPeakWindEstimate > 0.0) ? (1.25 * gpuPeakWindEstimate + 0.5 * configuredAllowance) : 0.0;
    return std::max({
        configuredAllowance, diagnosticWindAllowance, gpuPeakWindAllowance,
        resources.cachedAtmosphereDynamicsSpeedBound.requiredWindSpeedAllowanceMetersPerSecond,
    });
}

bool dispatchAtmosphereDynamicsStage(
    SDL_GPUCommandBuffer* commandBuffer, const GpuSimulationResources& resources,
    const AtmosphereDynamicsStageBuffers& buffers, const PlanetAtmosphereDynamicsUniforms& stageUniforms,
    const PlanetAtmosphereUniforms& atmosphereUniforms, const PlanetAtmosphereTracerUniforms& tracerUniforms,
    bool enableHorizontalTracerAdvection, std::uint32_t edgeWorkgroupCount, std::uint32_t cellWorkgroupCount
) noexcept {
    // Substep Group 4: 122,880 SCVT well-balanced 2-layer atmosphere edge fluxes.
    {
        SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetAtmosphereEdgeFluxBuffer, false};
        SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
        if (fluxPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(fluxPass, resources.planetAtmosphereEdgeFluxPipeline);
        SDL_GPUBuffer* readOnlyBuffers[4] = {
            resources.planetEdgeBuffer, resources.planetTopologyBuffer,
            buffers.activePlanetCell, buffers.stageInputAtmosphere,
        };
        SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 4U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stageUniforms, sizeof(stageUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_DispatchGPUCompute(fluxPass, edgeWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(fluxPass);
    }
    // Substep Groups 5-7: Conservative 2-layer SCVT tracer FCT transport sharing exact stage air fluxes (#385).
    if (enableHorizontalTracerAdvection &&
        !dispatchPlanetAtmosphereTracerAdvectionSubstep(
            commandBuffer, resources, buffers.stageInputAtmosphere, buffers.baseAtmosphere,
            buffers.stageInputTracer, buffers.baseTracerReadOnly, buffers.stageOutputTracer,
            stageUniforms, atmosphereUniforms, tracerUniforms
        )) {
        return false;
    }
    // Substep Group 8: 40,962 SCVT cell update + peak wave-speed workgroup telemetry (#384).
    {
        SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{buffers.stageOutputAtmosphere, false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmospherePeakWaveSpeedBuffer, false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
        if (cellPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cellPass, resources.planetAtmosphereCellUpdatePipeline);
        SDL_GPUBuffer* readOnlyBuffers[6] = {
            resources.planetTopologyBuffer, resources.planetEdgeBuffer,
            buffers.activePlanetCell, buffers.stageInputAtmosphere,
            resources.planetAtmosphereEdgeFluxBuffer, buffers.baseAtmosphere,
        };
        SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 6U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stageUniforms, sizeof(stageUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_DispatchGPUCompute(cellPass, cellWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(cellPass);
    }
    return true;
}

} // namespace

derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule planPlanetAtmosphereDynamicsChunkSchedule(
    const GpuSimulationResources& resources, const engine::world::SimulationWorldState& worldState,
    double remainingStepDeltaSeconds
) noexcept {
    const double referenceTemperatureKelvin =
        resolveReferenceAtmosphereDynamicsTemperatureKelvin(resources, worldState);
    const double requiredWindAllowanceMetersPerSecond =
        resolveRequiredAtmosphereDynamicsWindAllowanceMetersPerSecond(resources, worldState, referenceTemperatureKelvin);
    return derivean::simulation::planet::computeAtmosphereDynamicsSubstepSchedule(
        worldState.planetConfiguration, worldState.planetGrid.minimumCellWidthMeters,
        remainingStepDeltaSeconds, referenceTemperatureKelvin, requiredWindAllowanceMetersPerSecond
    );
}

bool dispatchPlanetAtmosphereDynamicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer, GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms, const PlanetAtmosphereTracerUniforms& tracerUniforms,
    bool enableHorizontalTracerAdvection,
    const derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule& schedule,
    double signedCoriolisAngularVelocityRadiansPerSecond, bool resetPeakWaveSpeedTelemetry
) noexcept {
    if (commandBuffer == nullptr || resources.planetAtmosphereEdgeFluxPipeline == nullptr ||
        resources.planetAtmosphereCellUpdatePipeline == nullptr ||
        resources.planetAtmosphereEdgeFluxBuffer == nullptr || resources.planetAtmosphereStageBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedBuffer == nullptr ||
        (enableHorizontalTracerAdvection && resources.planetAtmosphereTracerStageBuffer == nullptr) ||
        resources.planetCellCount == 0U || resources.planetEdgeCount == 0U) {
        return false;
    }
    if (schedule.substepCount == 0U || schedule.substepDeltaSeconds <= 0.0) {
        resources.planetAtmosphereDynamicsSubstepDurationSeconds = 0.0;
        return true;
    }
    if (schedule.substepDeltaSeconds > schedule.maximumSafeSubstepSeconds * (1.0 + 1.0e-12)) {
        return false;
    }
    if (resetPeakWaveSpeedTelemetry &&
        !clearAtmospherePeakWaveSpeedTelemetryOnCommandBuffer(commandBuffer, resources)) {
        return false;
    }

    const PlanetAtmosphereDynamicsUniforms stageOneUniforms = buildPlanetAtmosphereDynamicsUniforms(
        resources.planetEdgeCount, resources.planetCellCount, schedule.substepDeltaSeconds,
        signedCoriolisAngularVelocityRadiansPerSecond, worldState.planetConfiguration, activeProcessToggles
    );
    PlanetAtmosphereDynamicsUniforms stageTwoUniforms = stageOneUniforms;
    if (stageTwoUniforms.numericalStabilityParameters.w > 0.5f) {
        stageTwoUniforms.numericalStabilityParameters.w = 2.0f;
    }
    const std::uint32_t edgeWorkgroupCount = (resources.planetEdgeCount + 63U) / 64U;
    const std::uint32_t cellWorkgroupCount = (resources.planetCellCount + 63U) / 64U;
    SDL_GPUBuffer* activePlanetCellBuffer = resources.planetCellStateBuffers[resources.activePlanetBufferIndex];

    // Two-stage Lawson (1967) integrating-factor SSP-RK2 (Shu & Osher 1988; Gottlieb, Shu & Tadmor 2001):
    // Stage 1 advances air + tracer predictors with exact Coriolis rotation; Stage 2 matches base rotation,
    // forms the 48-bit convex blend, and applies drag, vertical exchange, and tracer removal once per substep.
    for (std::uint32_t substepIndex = 0U; substepIndex < schedule.substepCount; ++substepIndex) {
        SDL_GPUBuffer* baseAtmosphere =
            resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex];
        const std::uint32_t nextAtmosphereIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
        SDL_GPUBuffer* nextAtmosphere = resources.planetAtmosphereCellStateBuffers[nextAtmosphereIndex];
        SDL_GPUBuffer* baseTracer =
            resources.planetAtmosphereTracerCellStateBuffers[resources.activePlanetAtmosphereTracerBufferIndex];
        const std::uint32_t nextTracerIndex = selectWritablePlanetAtmosphereTracerBufferIndex(resources);
        SDL_GPUBuffer* nextTracer = resources.planetAtmosphereTracerCellStateBuffers[nextTracerIndex];

        const AtmosphereDynamicsStageBuffers stageOneBuffers{
            activePlanetCellBuffer, baseAtmosphere, baseAtmosphere, resources.planetAtmosphereStageBuffer,
            baseTracer, nextTracer, resources.planetAtmosphereTracerStageBuffer,
        };
        const AtmosphereDynamicsStageBuffers stageTwoBuffers{
            activePlanetCellBuffer, resources.planetAtmosphereStageBuffer, baseAtmosphere, nextAtmosphere,
            resources.planetAtmosphereTracerStageBuffer, baseTracer, nextTracer,
        };
        if (!dispatchAtmosphereDynamicsStage(
                commandBuffer, resources, stageOneBuffers, stageOneUniforms, atmosphereUniforms, tracerUniforms,
                enableHorizontalTracerAdvection, edgeWorkgroupCount, cellWorkgroupCount
            ) ||
            !dispatchAtmosphereDynamicsStage(
                commandBuffer, resources, stageTwoBuffers, stageTwoUniforms, atmosphereUniforms, tracerUniforms,
                enableHorizontalTracerAdvection, edgeWorkgroupCount, cellWorkgroupCount
            )) {
            return false;
        }
        resources.activePlanetAtmosphereBufferIndex = nextAtmosphereIndex;
        if (enableHorizontalTracerAdvection) {
            resources.activePlanetAtmosphereTracerBufferIndex = nextTracerIndex;
        }
    }
    return true;
}

} // namespace derivean::render::simulation
