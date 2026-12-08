#include "planet/fn/DispatchPlanetAtmosphereDynamics.hpp"

#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/fn/BuildPlanetAtmosphereDynamicsUniforms.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::render::simulation {

namespace {

double resolveReferenceAtmosphereDynamicsTemperatureKelvin(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState
) noexcept {
    const auto& planetConfiguration = worldState.planetConfiguration;
    const auto& atmosphereConfiguration = planetConfiguration.atmosphereConfiguration;
    const bool useCachedResetStateOnly = resources.pendingFrameSubmission.recordedPlanetReset;
    const double minimumTemperature = std::max(atmosphereConfiguration.minimumAtmosphereTemperatureKelvin, 1.0);
    double referenceTemperature = std::max({
        atmosphereConfiguration.initialLowerLayerTemperatureKelvin,
        atmosphereConfiguration.initialUpperLayerTemperatureKelvin,
        resources.cachedAtmosphereDynamicsSpeedBound.referenceTemperatureKelvin,
        minimumTemperature,
    });
    if (!useCachedResetStateOnly) {
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        referenceTemperature = std::max({
            referenceTemperature,
            diagnostics.meanLowerAtmosphereTemperatureKelvin,
            diagnostics.meanUpperAtmosphereTemperatureKelvin,
        });
        const bool surfaceThermallyCoupled =
            atmosphereConfiguration.sensibleHeatTransferCoefficient > 0.0 ||
            planetConfiguration.enableRadiativeCoolingToSpace ||
            planetConfiguration.astronomyConfiguration.enableSolarInsolation;
        if (surfaceThermallyCoupled) {
            referenceTemperature = std::max({
                referenceTemperature,
                planetConfiguration.initialMeanTemperatureKelvin,
                diagnostics.maximumTemperatureKelvin,
            });
        }
    }
    return referenceTemperature;
}

double resolveRequiredAtmosphereDynamicsWindAllowanceMetersPerSecond(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double referenceTemperatureKelvin
) noexcept {
    const auto& atmosphereConfiguration = worldState.planetConfiguration.atmosphereConfiguration;
    const double configuredAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);
    if (resources.pendingFrameSubmission.recordedPlanetReset) {
        return std::max(
            configuredAllowance,
            resources.cachedAtmosphereDynamicsSpeedBound.requiredWindSpeedAllowanceMetersPerSecond
        );
    }
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double diagnosticMaximumWind = std::max({
        diagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond,
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond,
        0.0,
    });
    const double diagnosticWindAllowance = (diagnosticMaximumWind > 0.0)
        ? (1.25 * diagnosticMaximumWind + configuredAllowance)
        : configuredAllowance;
    const double acousticSpeed =
        derivean::simulation::planet::computeAtmosphereAcousticWaveSpeedMetersPerSecond(
            atmosphereConfiguration, referenceTemperatureKelvin
        );
    const double gpuPeakWindEstimate =
        std::max(0.0, resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond - acousticSpeed);
    const double gpuPeakWindAllowance = (gpuPeakWindEstimate > 0.0)
        ? (1.25 * gpuPeakWindEstimate + 0.5 * configuredAllowance)
        : 0.0;
    return std::max({
        configuredAllowance,
        diagnosticWindAllowance,
        gpuPeakWindAllowance,
        resources.cachedAtmosphereDynamicsSpeedBound.requiredWindSpeedAllowanceMetersPerSecond,
    });
}

bool dispatchAtmosphereDynamicsStage(
    SDL_GPUCommandBuffer* commandBuffer,
    const GpuSimulationResources& resources,
    SDL_GPUBuffer* activePlanetCellBuffer,
    SDL_GPUBuffer* stageInputAtmosphereBuffer,
    SDL_GPUBuffer* baseAtmosphereBuffer,
    SDL_GPUBuffer* stageOutputAtmosphereBuffer,
    const PlanetAtmosphereDynamicsUniforms& stageUniforms,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    std::uint32_t edgeWorkgroupCount,
    std::uint32_t cellWorkgroupCount
) noexcept {
    {
        SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetAtmosphereEdgeFluxBuffer, false};
        SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
        if (fluxPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(fluxPass, resources.planetAtmosphereEdgeFluxPipeline);
        SDL_GPUBuffer* readOnlyBuffers[4] = {
            resources.planetEdgeBuffer,
            resources.planetTopologyBuffer,
            activePlanetCellBuffer,
            stageInputAtmosphereBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 4U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &stageUniforms, sizeof(stageUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
        SDL_DispatchGPUCompute(fluxPass, edgeWorkgroupCount, 1U, 1U);
        SDL_EndGPUComputePass(fluxPass);
    }
    {
        SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
            SDL_GPUStorageBufferReadWriteBinding{stageOutputAtmosphereBuffer, false},
            SDL_GPUStorageBufferReadWriteBinding{resources.planetAtmospherePeakWaveSpeedBuffer, false},
        };
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
        if (cellPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(cellPass, resources.planetAtmosphereCellUpdatePipeline);
        SDL_GPUBuffer* readOnlyBuffers[6] = {
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            activePlanetCellBuffer,
            stageInputAtmosphereBuffer,
            resources.planetAtmosphereEdgeFluxBuffer,
            baseAtmosphereBuffer,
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
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double remainingStepDeltaSeconds
) noexcept {
    const double referenceTemperatureKelvin =
        resolveReferenceAtmosphereDynamicsTemperatureKelvin(resources, worldState);
    const double requiredWindAllowanceMetersPerSecond =
        resolveRequiredAtmosphereDynamicsWindAllowanceMetersPerSecond(
            resources, worldState, referenceTemperatureKelvin
        );
    return derivean::simulation::planet::computeAtmosphereDynamicsSubstepSchedule(
        worldState.planetConfiguration,
        worldState.planetGrid.minimumCellWidthMeters,
        remainingStepDeltaSeconds,
        referenceTemperatureKelvin,
        requiredWindAllowanceMetersPerSecond
    );
}

bool dispatchPlanetAtmosphereDynamicsSubsteps(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    const derivean::simulation::pipeline::SimulationPlanToggleState& activeProcessToggles,
    const PlanetAtmosphereUniforms& atmosphereUniforms,
    const derivean::simulation::planet::AtmosphereDynamicsSubstepSchedule& schedule,
    double signedCoriolisAngularVelocityRadiansPerSecond,
    bool resetPeakWaveSpeedTelemetry
) noexcept {
    if (commandBuffer == nullptr ||
        resources.planetAtmosphereEdgeFluxPipeline == nullptr ||
        resources.planetAtmosphereCellUpdatePipeline == nullptr ||
        resources.planetAtmosphereEdgeFluxBuffer == nullptr ||
        resources.planetAtmosphereStageBuffer == nullptr ||
        resources.planetAtmospherePeakWaveSpeedBuffer == nullptr ||
        resources.planetCellCount == 0U ||
        resources.planetEdgeCount == 0U) {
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
        resources.planetEdgeCount,
        resources.planetCellCount,
        schedule.substepDeltaSeconds,
        signedCoriolisAngularVelocityRadiansPerSecond,
        worldState.planetConfiguration,
        activeProcessToggles
    );
    PlanetAtmosphereDynamicsUniforms stageTwoUniforms = stageOneUniforms;
    if (stageTwoUniforms.numericalStabilityParameters.w > 0.5f) {
        stageTwoUniforms.numericalStabilityParameters.w = 2.0f;
    }
    const std::uint32_t edgeWorkgroupCount = (resources.planetEdgeCount + 63U) / 64U;
    const std::uint32_t cellWorkgroupCount = (resources.planetCellCount + 63U) / 64U;
    SDL_GPUBuffer* activePlanetCellBuffer = resources.planetCellStateBuffers[resources.activePlanetBufferIndex];

    // Two-stage Lawson (1967) integrating-factor SSP-RK2 (Shu & Osher 1988; Gottlieb, Shu & Tadmor 2001):
    // Stage 1 applies exact Coriolis rotation once to the hyperbolic predictor, and Stage 2 matches the
    // rotation on the base state before the 48-bit convex blend, drag, and vertical exchange.
    for (std::uint32_t substepIndex = 0U; substepIndex < schedule.substepCount; ++substepIndex) {
        SDL_GPUBuffer* baseAtmosphereBuffer =
            resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex];
        const std::uint32_t nextAtmosphereBufferIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
        SDL_GPUBuffer* nextAtmosphereBuffer = resources.planetAtmosphereCellStateBuffers[nextAtmosphereBufferIndex];

        if (!dispatchAtmosphereDynamicsStage(
                commandBuffer, resources, activePlanetCellBuffer,
                baseAtmosphereBuffer, baseAtmosphereBuffer, resources.planetAtmosphereStageBuffer,
                stageOneUniforms, atmosphereUniforms, edgeWorkgroupCount, cellWorkgroupCount
            ) ||
            !dispatchAtmosphereDynamicsStage(
                commandBuffer, resources, activePlanetCellBuffer,
                resources.planetAtmosphereStageBuffer, baseAtmosphereBuffer, nextAtmosphereBuffer,
                stageTwoUniforms, atmosphereUniforms, edgeWorkgroupCount, cellWorkgroupCount
            )) {
            return false;
        }
        resources.activePlanetAtmosphereBufferIndex = nextAtmosphereBufferIndex;
    }

    return true;
}

} // namespace derivean::render::simulation
