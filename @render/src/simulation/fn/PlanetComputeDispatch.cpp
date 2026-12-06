// Cohesive GPU planet continuum step, continuous solar/interior jump dispatch, and epoch-stamped readback sync (465 lines).
#include "simulation/fn/PlanetComputeDispatch.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "simulation/fn/ComputeGpuPlanetDiagnostics.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/type/PlanetCellUpdateUniforms.hpp"
#include "simulation/type/PlanetEdgeFluxUniforms.hpp"
#include "simulation/type/RadiativeJumpUniforms.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace derivean::render::simulation {

namespace {

void packInteriorUniformVectors(
    const derivean::simulation::planet::PlanetConfiguration& planetConfiguration,
    double startElapsedSeconds,
    double deltaSeconds,
    glm::vec4& outReservoirParameters,
    glm::vec4& outCrustParameters,
    glm::vec4& outConvectionParameters,
    glm::vec4& outPlumeParameters
) noexcept {
    const auto& interior = planetConfiguration.interiorConfiguration;
    const double mantleArealHeatCapacity =
        derivean::simulation::interior::computeMantleArealHeatCapacityJoulesPerSquareMeterKelvin(interior);
    const double startAgeSeconds =
        planetConfiguration.astronomyConfiguration.initialEpochAgeSeconds + startElapsedSeconds;
    const double radiogenicDeltaKelvin = interior.enableInteriorGeothermalHeat
        ? derivean::simulation::interior::computeIntervalRadiogenicMantleDeltaTemperatureKelvin(
              interior, startAgeSeconds, deltaSeconds
          )
        : 0.0;
    const std::uint32_t flags =
        (interior.enableInteriorGeothermalHeat ? 1U : 0U) |
        (interior.enableCrustalGrowth ? 2U : 0U) |
        (interior.enableMantleConvectionAndPlumes ? 4U : 0U);

    outReservoirParameters = glm::vec4{
        static_cast<float>(interior.initialMantlePotentialTemperatureKelvin),
        static_cast<float>(interior.minimumMantleTemperatureKelvin),
        static_cast<float>(mantleArealHeatCapacity),
        static_cast<float>(radiogenicDeltaKelvin),
    };
    outCrustParameters = glm::vec4{
        static_cast<float>(interior.crustThermalConductivityWattsPerMeterKelvin),
        static_cast<float>(interior.convectiveBoundaryLayerMinimumThicknessMeters),
        static_cast<float>(interior.crustThermalDiffusivitySquareMetersPerSecond),
        static_cast<float>(interior.maximumLithosphereThicknessMeters),
    };
    outConvectionParameters = glm::vec4{
        static_cast<float>(interior.convectiveReferenceTemperatureKelvin),
        static_cast<float>(interior.convectiveReferenceHeatFluxWattsPerSquareMeter),
        static_cast<float>(interior.convectiveNusseltExponent),
        static_cast<float>(flags),
    };
    outPlumeParameters = glm::vec4{
        static_cast<float>(interior.plumeHeatPipeThresholdTemperatureKelvin),
        static_cast<float>(interior.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin),
        static_cast<float>(interior.plumeBoundaryLayerThinningSensitivity),
        static_cast<float>(interior.mantleLateralConvectiveDiffusivitySquareMetersPerSecond),
    };
}

} // namespace

RadiativeJumpUniforms buildRadiativeJumpUniforms(
    std::uint32_t elementCount,
    const engine::world::SimulationWorldState& worldState,
    const engine::voxel::SurfaceAnchor& surfaceAnchor,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    RadiativeJumpUniforms jumpUniforms{};
    jumpUniforms.elementCount = elementCount;
    jumpUniforms.jumpDeltaSeconds = static_cast<float>(jumpDeltaSeconds);
    jumpUniforms.spaceBackgroundTemperatureKelvin =
        static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
    jumpUniforms.thermalMixedLayerReferenceDepthMeters =
        static_cast<float>(worldState.planetConfiguration.referenceFluidDepthMeters);

    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
        orbitConfig, startElapsedSeconds + 0.5 * jumpDeltaSeconds
    );
    const auto arc = derivean::simulation::astronomy::computeSolarIntervalArcParameters(
        orbitConfig, startElapsedSeconds, jumpDeltaSeconds
    );
    const float solarConstant =
        (worldState.planetConfiguration.enableRadiativeCoolingToSpace && orbitConfig.enableSolarInsolation)
            ? static_cast<float>(arc.solarConstantWattsPerSquareMeter)
            : 0.0f;

    jumpUniforms.sunDirectionAndSolarConstant = glm::vec4{
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateX),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateY),
        static_cast<float>(midAstronomy.sunDirectionUnit.coordinateZ),
        solarConstant,
    };
    jumpUniforms.solarArcPhaseParameters = glm::vec4{
        static_cast<float>(arc.startSubsolarWestRadians),
        static_cast<float>(arc.fullSolarDayCount),
        static_cast<float>(arc.remainderDeltaHourAngleRadians),
        static_cast<float>(arc.totalDeltaHourAngleRadians),
    };
    jumpUniforms.solarArcGeometryParameters = glm::vec4{
        static_cast<float>(arc.midpointDeclinationRadians),
        static_cast<float>(std::sin(arc.midpointDeclinationRadians)),
        static_cast<float>(std::cos(arc.midpointDeclinationRadians)),
        0.0f,
    };

    const auto& anchorDir = surfaceAnchor.anchorDirection;
    jumpUniforms.surfaceAnchorDirection = glm::vec4{
        static_cast<float>(anchorDir.coordinateX),
        static_cast<float>(anchorDir.coordinateY),
        static_cast<float>(anchorDir.coordinateZ),
        worldState.planetConfiguration.enableRadiativeCoolingToSpace ? 1.0f : 0.0f,
    };
    packInteriorUniformVectors(
        worldState.planetConfiguration,
        startElapsedSeconds,
        jumpDeltaSeconds,
        jumpUniforms.interiorReservoirParameters,
        jumpUniforms.interiorCrustParameters,
        jumpUniforms.interiorConvectionParameters,
        jumpUniforms.interiorPlumeParameters
    );
    const auto& interior = worldState.planetConfiguration.interiorConfiguration;
    jumpUniforms.surfaceInteriorAnchorState = glm::vec4{
        0.0f,
        0.0f,
        static_cast<float>(interior.crustSolidusTemperatureKelvin),
        (interior.enableInteriorGeothermalHeat && interior.enableMantleConvectionAndPlumes)
            ? static_cast<float>(interior.mantleConvectiveReturnDiffusivitySquareMetersPerSecond)
            : 0.0f,
    };
    return jumpUniforms;
}

void beginPlanetWriteOnCommandBuffer(
    GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* commandBuffer
) noexcept {
    if (commandBuffer != nullptr && commandBuffer != resources.activeRecordingCommandBuffer) {
        resources.activeRecordingCommandBuffer = commandBuffer;
        resources.preRecordPlanetElapsedSeconds = resources.gpuPlanetCommittedElapsedSeconds;
        resources.preRecordPlanetStepCount = resources.gpuPlanetCommittedStepCount;
    }
}

void dispatchPlanetContinuumStep(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double stepDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || stepDeltaSeconds <= 0.0) {
        return;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);

    resources.lastPlanetStepDeltaSeconds = stepDeltaSeconds;

    // Pass A: 122,880 orthogonal Voronoi-Delaunay edge fluxes.
    {
        SDL_GPUStorageBufferReadWriteBinding fluxBinding{resources.planetEdgeFluxBuffer, false};
        SDL_GPUComputePass* fluxPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &fluxBinding, 1U);
        SDL_BindGPUComputePipeline(fluxPass, resources.planetEdgeFluxPipeline);
        SDL_GPUBuffer* readOnlyBuffers[3] = {
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetTopologyBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(fluxPass, 0U, readOnlyBuffers, 3U);

        const auto& interior = worldState.planetConfiguration.interiorConfiguration;
        PlanetEdgeFluxUniforms edgeUniforms{};
        edgeUniforms.edgeCount = resources.planetEdgeCount;
        edgeUniforms.gravityMetersPerSecondSquared =
            static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
        edgeUniforms.mantleLateralDiffusivitySquareMetersPerSecond =
            (interior.enableInteriorGeothermalHeat && interior.enableMantleConvectionAndPlumes)
                ? static_cast<float>(interior.mantleLateralConvectiveDiffusivitySquareMetersPerSecond)
                : 0.0f;
        edgeUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
        edgeUniforms.mantleConvectiveReturnDiffusivitySquareMetersPerSecond =
            (interior.enableInteriorGeothermalHeat && interior.enableMantleConvectionAndPlumes)
                ? static_cast<float>(interior.mantleConvectiveReturnDiffusivitySquareMetersPerSecond)
                : 0.0f;
        edgeUniforms.initialMantlePotentialTemperatureKelvin =
            static_cast<float>(interior.initialMantlePotentialTemperatureKelvin);
        edgeUniforms.crustSolidusTemperatureKelvin =
            static_cast<float>(interior.crustSolidusTemperatureKelvin);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &edgeUniforms, sizeof(edgeUniforms));
        SDL_DispatchGPUCompute(fluxPass, (resources.planetEdgeCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(fluxPass);
    }

    // Pass B: 40,962 SCVT cell updates + constitutive rheology + Stefan-Boltzmann radiative cooling.
    {
        const std::uint32_t nextPlanetIndex = 1U - resources.activePlanetBufferIndex;
        SDL_GPUStorageBufferReadWriteBinding cellBinding{resources.planetCellStateBuffers[nextPlanetIndex], false};
        SDL_GPUComputePass* cellPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &cellBinding, 1U);
        SDL_BindGPUComputePipeline(cellPass, resources.planetCellUpdatePipeline);
        SDL_GPUBuffer* readOnlyBuffers[5] = {
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetEdgeFluxBuffer,
            resources.materialTableBuffer,
        };
        SDL_BindGPUComputeStorageBuffers(cellPass, 0U, readOnlyBuffers, 5U);

        const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
        const auto midAstronomy = derivean::simulation::astronomy::evaluatePlanetaryAstronomy(
            orbitConfig, startElapsedSeconds + 0.5 * stepDeltaSeconds
        );
        const float solarConstant =
            (worldState.planetConfiguration.enableRadiativeCoolingToSpace && orbitConfig.enableSolarInsolation)
                ? static_cast<float>(midAstronomy.solarConstantWattsPerSquareMeter)
                : 0.0f;

        PlanetCellUpdateUniforms cellUniforms{};
        cellUniforms.cellCount = resources.planetCellCount;
        cellUniforms.stepDeltaSeconds = static_cast<float>(stepDeltaSeconds);
        cellUniforms.gravityMetersPerSecondSquared =
            static_cast<float>(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared);
        cellUniforms.minimumTurbulentDragCoefficient =
            static_cast<float>(worldState.planetConfiguration.turbulentBasalDragCoefficient);
        cellUniforms.spaceBackgroundTemperatureKelvin =
            static_cast<float>(worldState.planetConfiguration.spaceBackgroundTemperatureKelvin);
        cellUniforms.radiativeCoolingEnabledFlag =
            worldState.planetConfiguration.enableRadiativeCoolingToSpace ? 1.0f : 0.0f;
        cellUniforms.coriolisSpinAngularVelocityRadiansPerSecond =
            orbitConfig.enableCoriolisForce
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
            startElapsedSeconds,
            stepDeltaSeconds,
            cellUniforms.interiorReservoirParameters,
            cellUniforms.interiorCrustParameters,
            cellUniforms.interiorConvectionParameters,
            cellUniforms.interiorPlumeParameters
        );
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &cellUniforms, sizeof(cellUniforms));
        SDL_DispatchGPUCompute(cellPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(cellPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
        resources.gpuPlanetCommittedElapsedSeconds = startElapsedSeconds + stepDeltaSeconds;
        resources.gpuPlanetCommittedStepCount += 1ULL;
    }
}

void dispatchPlanetRadiativeCoolingPass(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    double startElapsedSeconds,
    double jumpDeltaSeconds
) noexcept {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return;
    }
    beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
    if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
        worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
        const std::uint32_t nextPlanetIndex = 1U - resources.activePlanetBufferIndex;
        SDL_GPUStorageBufferReadWriteBinding planetBinding{
            resources.planetCellStateBuffers[nextPlanetIndex],
            false,
        };
        SDL_GPUComputePass* jumpPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &planetBinding, 1U);
        SDL_BindGPUComputePipeline(jumpPass, resources.planetRadiativeJumpPipeline);
        SDL_GPUBuffer* readOnlyBuffers[4] = {
            resources.materialTableBuffer,
            resources.planetTopologyBuffer,
            resources.planetEdgeBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
        };
        SDL_BindGPUComputeStorageBuffers(jumpPass, 0U, readOnlyBuffers, 4U);

        const RadiativeJumpUniforms jumpUniforms = buildRadiativeJumpUniforms(
            resources.planetCellCount, worldState, worldState.surfaceAnchor, startElapsedSeconds, jumpDeltaSeconds
        );
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &jumpUniforms, sizeof(jumpUniforms));
        SDL_DispatchGPUCompute(jumpPass, (resources.planetCellCount + 63U) / 64U, 1U, 1U);
        SDL_EndGPUComputePass(jumpPass);
        resources.activePlanetBufferIndex = nextPlanetIndex;
    }
    resources.gpuPlanetCommittedElapsedSeconds = startElapsedSeconds + jumpDeltaSeconds;
    resources.gpuPlanetCommittedStepCount += 1ULL;
}

void applyPlanetSnapshotToWorldState(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    std::span<const engine::gpu::GpuPlanetCellState> snapshot,
    double capturedElapsedTimeSeconds,
    std::uint64_t capturedStepCount
) {
    const std::size_t cellCount = std::min<std::size_t>(snapshot.size(), worldState.planetGrid.totalCellCount);
    auto& livePlanet = worldState.currentPlanetState;
    livePlanet.elapsedTimeSeconds = capturedElapsedTimeSeconds;
    livePlanet.completedStepCount = capturedStepCount;
    if (livePlanet.solidFraction.size() < cellCount) {
        livePlanet.solidFraction.resize(cellCount, 0.0);
    }
    if (livePlanet.cellMaterialIdentifiers.size() < cellCount) {
        livePlanet.cellMaterialIdentifiers.resize(cellCount, livePlanet.primaryFluidMaterial);
    }
    if (livePlanet.cumulativeRadiatedDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeRadiatedDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.incomingShortwaveFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeAbsorbedSolarDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeAbsorbedSolarDepthTemperature.resize(cellCount, 0.0);
    }
    if (livePlanet.mantleTemperatureDeltaKelvin.size() < cellCount) {
        livePlanet.mantleTemperatureDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.crustThicknessMeters.size() < cellCount) {
        livePlanet.crustThicknessMeters.resize(cellCount, 0.0);
    }
    if (livePlanet.basalGeothermalFluxWattsPerSquareMeter.size() < cellCount) {
        livePlanet.basalGeothermalFluxWattsPerSquareMeter.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeRadiogenicMantleDeltaKelvin.size() < cellCount) {
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin.resize(cellCount, 0.0);
    }
    if (livePlanet.cumulativeGeothermalDepthTemperature.size() < cellCount) {
        livePlanet.cumulativeGeothermalDepthTemperature.resize(cellCount, 0.0);
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const engine::gpu::GpuPlanetCellState& gpuState = snapshot[cellIndex];
        livePlanet.fluidDepthMeters[cellIndex] = static_cast<double>(gpuState.fluidDepthMeters);
        livePlanet.bedrockElevationMeters[cellIndex] = static_cast<double>(gpuState.bedrockElevationMeters);
        livePlanet.momentumComponentX[cellIndex] = static_cast<double>(gpuState.momentumComponentX);
        livePlanet.momentumComponentY[cellIndex] = static_cast<double>(gpuState.momentumComponentY);
        livePlanet.momentumComponentZ[cellIndex] = static_cast<double>(gpuState.momentumComponentZ);
        livePlanet.depthTemperatureProduct[cellIndex] =
            static_cast<double>(gpuState.depthTemperatureProduct) +
            static_cast<double>(gpuState.depthTemperatureProductLow);
        livePlanet.temperatureKelvin[cellIndex] = static_cast<double>(gpuState.temperatureKelvin);
        livePlanet.solidFraction[cellIndex] =
            std::clamp(static_cast<double>(gpuState.solidFraction), 0.0, 1.0);
        const std::uint32_t gpuMaterialSlot = static_cast<std::uint32_t>(
            std::clamp(std::lround(static_cast<double>(gpuState.gpuMaterialIndex)), 0L, 127L)
        );
        livePlanet.cellMaterialIdentifiers[cellIndex] =
            derivean::simulation::material::decodeGpuMaterialTableIndex(gpuMaterialSlot);
        livePlanet.depthRateMetersPerSecond[cellIndex] = static_cast<double>(gpuState.depthRateMetersPerSecond);
        livePlanet.temperatureRateKelvinPerSecond[cellIndex] = static_cast<double>(gpuState.temperatureRateKelvinPerSecond);
        livePlanet.cumulativeRadiatedDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperature) +
            static_cast<double>(gpuState.cumulativeRadiatedDepthTemperatureLow);
        livePlanet.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.outgoingLongwaveFluxWattsPerSquareMeter);
        livePlanet.incomingShortwaveFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.incomingShortwaveFluxWattsPerSquareMeter);
        livePlanet.cumulativeAbsorbedSolarDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperature) +
            static_cast<double>(gpuState.cumulativeAbsorbedSolarDepthTemperatureLow);
        livePlanet.mantleTemperatureDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.mantleTemperatureDeltaHigh) +
            static_cast<double>(gpuState.mantleTemperatureDeltaLow);
        livePlanet.crustThicknessMeters[cellIndex] = static_cast<double>(gpuState.crustThicknessMeters);
        livePlanet.basalGeothermalFluxWattsPerSquareMeter[cellIndex] =
            static_cast<double>(gpuState.basalGeothermalFluxWattsPerSquareMeter);
        livePlanet.cumulativeRadiogenicMantleDeltaKelvin[cellIndex] =
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaHigh) +
            static_cast<double>(gpuState.cumulativeRadiogenicMantleDeltaLow);
        livePlanet.cumulativeGeothermalDepthTemperature[cellIndex] =
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureHigh) +
            static_cast<double>(gpuState.cumulativeGeothermalDepthTemperatureLow);
    }

    worldState.lastSyncedPlanetTimeSeconds = capturedElapsedTimeSeconds;
    worldState.latestPlanetDiagnostics = computeGpuPlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        snapshot,
        worldState.initialPlanetState.initialTotalFluidMassKilograms,
        worldState.initialPlanetState.initialTotalThermalEnergyJoules,
        worldState.initialPlanetState.initialTotalMantleEnergyJoules,
        capturedElapsedTimeSeconds,
        capturedStepCount,
        resources.lastPlanetStepDeltaSeconds,
        worldState.efficiencyThreadPool.get()
    );
    livePlanet.cumulativeRadiatedEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
    livePlanet.lastInstantaneousRadiatedPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts;
    livePlanet.cumulativeAbsorbedSolarEnergyJoules = worldState.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules;
    livePlanet.lastInstantaneousAbsorbedSolarPowerWatts = worldState.latestPlanetDiagnostics.instantaneousAbsorbedSolarPowerWatts;
    livePlanet.cumulativeRadiogenicEnergyJoules = worldState.latestPlanetDiagnostics.totalRadiogenicEnergyJoules;
    livePlanet.lastInstantaneousRadiogenicPowerWatts = worldState.latestPlanetDiagnostics.instantaneousRadiogenicPowerWatts;
    livePlanet.lastInstantaneousGeothermalPowerWatts = worldState.latestPlanetDiagnostics.instantaneousGeothermalPowerWatts;
}

bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) {
    // Retire any earlier in-flight async planet readback before reusing planetDownloadBuffer (#75).
    // Waiting on its fence guarantees the GPU has finished any earlier copy into planetDownloadBuffer,
    // and clearing the pending fence ensures a later poll cannot publish stale metadata over newer bytes.
    if (resources.pendingPlanetReadbackFence != nullptr) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        if (resources.pendingPlanetReadbackFence != resources.pendingProbeFence) {
            SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
        }
        resources.pendingPlanetReadbackFence = nullptr;
        resources.pendingPlanetReadbackGeneration = 0ULL;
    }

    const std::uint32_t planetBytes =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    if (!downloadBufferBlocking(
            resources.gpuDevice,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetDownloadBuffer,
            resources.planetReadbackScratch.data(),
            planetBytes
        )) {
        return false;
    }
    const bool hasUnsubmittedWritesOnCallerBuffer =
        (unsubmittedCommandBuffer != nullptr &&
         unsubmittedCommandBuffer == resources.activeRecordingCommandBuffer);
    const double residentElapsedSeconds = hasUnsubmittedWritesOnCallerBuffer
        ? resources.preRecordPlanetElapsedSeconds
        : resources.gpuPlanetCommittedElapsedSeconds;
    const std::uint64_t residentStepCount = hasUnsubmittedWritesOnCallerBuffer
        ? resources.preRecordPlanetStepCount
        : resources.gpuPlanetCommittedStepCount;
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        resources.activeRecordingCommandBuffer = nullptr;
    }

    const std::uint64_t syncGeneration = resources.nextPlanetReadbackGeneration++;
    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer, never
    // with metadata from unsubmitted compute passes recorded on an open command buffer (#87).
    applyPlanetSnapshotToWorldState(
        resources,
        worldState,
        resources.planetReadbackScratch,
        residentElapsedSeconds,
        residentStepCount
    );
    resources.publishedPlanetReadbackGeneration = syncGeneration;
    return true;
}

} // namespace derivean::render::simulation
