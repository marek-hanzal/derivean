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
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    return std::max({
        planetConfiguration.initialMeanTemperatureKelvin,
        atmosphereConfiguration.initialLowerLayerTemperatureKelvin,
        atmosphereConfiguration.initialUpperLayerTemperatureKelvin,
        diagnostics.meanLowerAtmosphereTemperatureKelvin,
        diagnostics.meanUpperAtmosphereTemperatureKelvin,
        diagnostics.maximumTemperatureKelvin,
        resources.cachedAtmosphereDynamicsSpeedBound.referenceTemperatureKelvin,
        300.0,
    });
}

double resolveRequiredAtmosphereDynamicsWindAllowanceMetersPerSecond(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double referenceTemperatureKelvin
) noexcept {
    const auto& atmosphereConfiguration = worldState.planetConfiguration.atmosphereConfiguration;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const double configuredAllowance =
        std::max(atmosphereConfiguration.referenceDynamicsWindSpeedAllowanceMetersPerSecond, 0.0);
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

    const PlanetAtmosphereDynamicsUniforms dynamicsUniforms = buildPlanetAtmosphereDynamicsUniforms(
        resources.planetEdgeCount,
        resources.planetCellCount,
        schedule.substepDeltaSeconds,
        signedCoriolisAngularVelocityRadiansPerSecond,
        worldState.planetConfiguration,
        activeProcessToggles
    );
    const std::uint32_t edgeWorkgroupCount = (resources.planetEdgeCount + 63U) / 64U;
    const std::uint32_t cellWorkgroupCount = (resources.planetCellCount + 63U) / 64U;
    SDL_GPUBuffer* activePlanetCellBuffer = resources.planetCellStateBuffers[resources.activePlanetBufferIndex];

    for (std::uint32_t substepIndex = 0U; substepIndex < schedule.substepCount; ++substepIndex) {
        SDL_GPUBuffer* currentAtmosphereInputBuffer =
            resources.planetAtmosphereCellStateBuffers[resources.activePlanetAtmosphereBufferIndex];

        // Substep Pass 1: 122,880 SCVT well-balanced 2-layer atmosphere edge fluxes.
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
                currentAtmosphereInputBuffer,
            };
            SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 4U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
            SDL_DispatchGPUCompute(fluxPass, edgeWorkgroupCount, 1U, 1U);
            SDL_EndGPUComputePass(fluxPass);
        }

        // Substep Pass 2: 40,962 SCVT cell update + peak wave-speed workgroup telemetry.
        {
            const std::uint32_t nextAtmosphereBufferIndex = selectWritablePlanetAtmosphereBufferIndex(resources);
            SDL_GPUStorageBufferReadWriteBinding cellBindings[2] = {
                SDL_GPUStorageBufferReadWriteBinding{
                    resources.planetAtmosphereCellStateBuffers[nextAtmosphereBufferIndex], false
                },
                SDL_GPUStorageBufferReadWriteBinding{
                    resources.planetAtmospherePeakWaveSpeedBuffer, false
                },
            };
            SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, cellBindings, 2U);
            if (cellPass == nullptr) {
                return false;
            }
            SDL_BindGPUComputePipeline(cellPass, resources.planetAtmosphereCellUpdatePipeline);
            SDL_GPUBuffer* readOnlyBuffers[5] = {
                resources.planetTopologyBuffer,
                resources.planetEdgeBuffer,
                activePlanetCellBuffer,
                currentAtmosphereInputBuffer,
                resources.planetAtmosphereEdgeFluxBuffer,
            };
            SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 5U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &dynamicsUniforms, sizeof(dynamicsUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 1U, &atmosphereUniforms, sizeof(atmosphereUniforms));
            SDL_DispatchGPUCompute(cellPass, cellWorkgroupCount, 1U, 1U);
            SDL_EndGPUComputePass(cellPass);
            resources.activePlanetAtmosphereBufferIndex = nextAtmosphereBufferIndex;
        }
    }

    return true;
}

} // namespace derivean::render::simulation
