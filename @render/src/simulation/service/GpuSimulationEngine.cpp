// Cohesive RAII facade coordinating GPU planet/surface steps, canonical macro-step jumps, orbital time-warp, 4-slot probe ring, and D3-gated epoch-synced readbacks (728 lines).
#include "simulation/service/GpuSimulationEngine.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "player/fn/StepPlayerLocomotion.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

namespace {

// Commits any pending GPU planet/surface resets onto `commandBuffer` before recording jumps, orbital warp,
// or live steps so same-frame Reset + Jump input preserves exact causal ordering (#91).
void applyPendingGpuResetsOnCommandBuffer(
    SDL_GPUCommandBuffer* commandBuffer,
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    engine::world::SimulationWorldState& worldState
) {
    if (resources.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }

    if (worldState.requiresGpuPlanetReset) {
        if (resources.pendingPlanetReadbackFence != nullptr) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
            if (!isFenceReferencedByProbeRing(resources, resources.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
            }
            resources.pendingPlanetReadbackFence = nullptr;
            resources.pendingPlanetReadbackGeneration = 0ULL;
        }
        resources.publishedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
        // Guarantee planet reset and any subsequent surface reset consume the exact same initial epoch (#75).
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.lastSyncedPlanetTimeSeconds = worldState.initialPlanetState.elapsedTimeSeconds;

        const auto resetPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        const auto resetMantleLayerStates =
            engine::gpu::buildGpuPlanetInitialMantleLayerStates(worldState.initialPlanetState);
        beginPlanetWriteOnCommandBuffer(resources, commandBuffer);
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice, commandBuffer,
            resources.planetCellStateBuffers[resources.activePlanetBufferIndex],
            resources.planetUploadStagingBuffer,
            resetPlanetStates.data(),
            static_cast<std::uint32_t>(resetPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState))
        );
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice, commandBuffer,
            resources.planetMantleLayerBuffers[resources.activePlanetBufferIndex],
            resources.planetMantleLayerUploadStagingBuffer,
            resetMantleLayerStates.data(),
            static_cast<std::uint32_t>(resetMantleLayerStates.size() * sizeof(engine::gpu::GpuPlanetMantleLayerState))
        );
        resources.gpuPlanetCommittedElapsedSeconds = worldState.initialPlanetState.elapsedTimeSeconds;
        resources.gpuPlanetCommittedStepCount = worldState.initialPlanetState.completedStepCount;
        const SurfaceAnchorInteriorColumn resetInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
        uploadSurfaceAnchorInteriorWithinCommandBuffer(commandBuffer, resources, resetInteriorColumn);
        resetSurfaceRegionPersistence(persistence, worldState, true);
        worldState.requiresGpuPlanetReset = false;
    }

    if (worldState.requiresGpuSurfaceReset) {
        const auto resetAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch resetSpatialPatch = engine::gpu::sampleSurfacePlanetSpatialPatch(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor
        );
        if (!dispatchSurfaceInitializeDomains(
                commandBuffer,
                resources,
                worldState.planetConfiguration,
                resetAnchorSample.specificEnthalpyEquivalentKelvin,
                worldState.currentPlanetState.primaryFluidMaterial,
                worldState.surfaceAnchor,
                worldState.elapsedSimulationSeconds,
                resetAnchorSample.fluidDepthMeters,
                resetSpatialPatch.hasSpatialSamples ? &resetSpatialPatch : nullptr
            )) {
            return;
        }
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
        uploadBufferWithinCommandBuffer(
            resources.gpuDevice, commandBuffer,
            resources.domainBoundaryLedgerBuffer, resources.ledgerUploadStagingBuffer,
            zeroLedger.data(), static_cast<std::uint32_t>(zeroLedger.size() * sizeof(SurfaceDomainLedgerEntry))
        );
        const SurfaceAnchorInteriorColumn resetSurfaceInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
        uploadSurfaceAnchorInteriorWithinCommandBuffer(commandBuffer, resources, resetSurfaceInteriorColumn);
        resources.domainShiftRemainderEastMeters.fill(0.0);
        resources.domainShiftRemainderNorthMeters.fill(0.0);
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;

        const auto resetEquilibrium = derivean::simulation::material::equilibratePhaseFromEnthalpy(
            resetAnchorSample.specificEnthalpyEquivalentKelvin,
            worldState.currentPlanetState.primaryFluidMaterial
        );
        const double resetSolidScale =
            1.0 - derivean::simulation::material::computeMobileLiquidFraction(resetEquilibrium.solidFraction);
        const auto resetCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
        const double resetReliefM = (resetSolidScale > 0.0)
            ? (resetSolidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
                  resetCrustRelief, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
              ))
            : 0.0;
        const float actualResetFootHeight = static_cast<float>(resetAnchorSample.surfaceElevationOffsetMeters + resetReliefM);
        resources.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
        resources.latestProbeResult.playerFootSurfaceHeightMeters = actualResetFootHeight;
        resources.latestProbeResult.footEastSurfaceHeightMeters = actualResetFootHeight;
        resources.latestProbeResult.footWestSurfaceHeightMeters = actualResetFootHeight;
        resources.latestProbeResult.footNorthSurfaceHeightMeters = actualResetFootHeight;
        resources.latestProbeResult.footSouthSurfaceHeightMeters = actualResetFootHeight;
        resources.latestProbeResult.footSolidFraction = static_cast<float>(resetEquilibrium.solidFraction);
        resources.publishedProbeSequence = resources.nextProbeSequence++;
        worldState.latestSurfaceProbeResult = resources.latestProbeResult;
        worldState.cameraState.surfacePositionMeters.y =
            actualResetFootHeight + worldState.cameraState.eyeHeightAboveSurfaceMeters;
        worldState.playerLocomotion.verticalVelocityMetersPerSecond = 0.0f;
        worldState.playerLocomotion.isGrounded = true;
        resetSurfaceRegionPersistence(persistence, worldState, false);
        worldState.requiresGpuSurfaceReset = false;
    }
}

} // namespace

GpuSimulationEngine::~GpuSimulationEngine() {
    shutdown();
}

bool GpuSimulationEngine::initialize(
    const device::GraphicsDevice& graphicsDevice,
    engine::world::SimulationWorldState& worldState
) {
    // Validate canonical Pass DAG invariants (cycles + mandatory Equilibration) before creating GPU pipelines.
    const auto planetGraph = derivean::simulation::pipeline::buildCanonicalPlanetStepGraph();
    const auto jumpGraph = derivean::simulation::pipeline::buildCanonicalRadiativeJumpGraph();
    const auto surfaceGraph = derivean::simulation::pipeline::buildCanonicalSurfaceStepGraph();
    if (!planetGraph.isValid || !jumpGraph.isValid || !surfaceGraph.isValid) {
        return false;
    }
    if (!initializeGpuSimulationResources(graphicsDevice, worldState, resources_)) {
        return false;
    }
    worldState.requiresGpuPlanetReset = false;
    worldState.requiresGpuSurfaceReset = false;
    resources_.activeRecordingCommandBuffer = nullptr;
    resources_.preRecordPlanetElapsedSeconds = worldState.elapsedSimulationSeconds;
    resources_.preRecordPlanetStepCount = worldState.completedSimulationSteps;
    resources_.gpuPlanetCommittedElapsedSeconds = worldState.elapsedSimulationSeconds;
    resources_.gpuPlanetCommittedStepCount = worldState.completedSimulationSteps;
    const auto initAnchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
        worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
        worldState.surfaceAnchor.anchorDirection
    );
    const auto initEquilibrium = derivean::simulation::material::equilibratePhaseFromEnthalpy(
        initAnchorSample.specificEnthalpyEquivalentKelvin,
        worldState.currentPlanetState.primaryFluidMaterial
    );
    const double initSolidScale =
        1.0 - derivean::simulation::material::computeMobileLiquidFraction(initEquilibrium.solidFraction);
    const auto initCrustRelief =
        engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
    const double initReliefM = (initSolidScale > 0.0)
        ? (initSolidScale * engine::gpu::evaluateSurfaceCrustReliefMeters(
              initCrustRelief, 0.0, 0.0, worldState.planetConfiguration.planetRadiusMeters
          ))
        : 0.0;
    const float initFootH = static_cast<float>(initAnchorSample.surfaceElevationOffsetMeters + initReliefM);
    resources_.latestProbeResult = engine::gpu::GpuSurfaceProbeResult{};
    resources_.latestProbeResult.playerFootSurfaceHeightMeters = initFootH;
    resources_.latestProbeResult.footEastSurfaceHeightMeters = initFootH;
    resources_.latestProbeResult.footWestSurfaceHeightMeters = initFootH;
    resources_.latestProbeResult.footNorthSurfaceHeightMeters = initFootH;
    resources_.latestProbeResult.footSouthSurfaceHeightMeters = initFootH;
    resources_.latestProbeResult.footSolidFraction = static_cast<float>(initEquilibrium.solidFraction);
    resources_.publishedProbeSequence = resources_.nextProbeSequence++;
    worldState.latestSurfaceProbeResult = resources_.latestProbeResult;
    if (worldState.cameraState.isWalkModeEnabled ||
        worldState.cameraState.surfacePositionMeters.y < initFootH + worldState.cameraState.eyeHeightAboveSurfaceMeters) {
        worldState.cameraState.surfacePositionMeters.y =
            initFootH + worldState.cameraState.eyeHeightAboveSurfaceMeters;
    }
    resetSurfaceRegionPersistence(persistence_, worldState, true);
    return true;
}

void GpuSimulationEngine::shutdown() noexcept {
    releaseGpuSimulationResources(resources_);
    persistence_ = SurfaceRegionPersistenceState{};
}

void GpuSimulationEngine::preparePendingSurfaceTransition(engine::world::SimulationWorldState& worldState) {
    simulation::preparePendingSurfaceTransition(resources_, persistence_, worldState);
}

void GpuSimulationEngine::dispatchTwoWaySurfaceCoupling(SDL_GPUCommandBuffer* commandBuffer) const noexcept {
    simulation::dispatchTwoWaySurfaceCoupling(commandBuffer, resources_);
}

void GpuSimulationEngine::dispatchRadiativeTimeJump(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double jumpDeltaSeconds
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr || jumpDeltaSeconds <= 0.0) {
        return;
    }
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);

    // Decompose into canonical deterministic macro-step quanta (#80, #83) so 1x(+10y), 10x(+1y),
    // and visible orbital time-warp execute the exact same sequence of canonical steps.
    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    double remainingSeconds = jumpDeltaSeconds;
    while (remainingSeconds > 1.0e-9) {
        const double stepSeconds =
            derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(orbitConfig, remainingSeconds);
        const double stepStartSeconds = worldState.elapsedSimulationSeconds;
        worldState.elapsedSimulationSeconds += stepSeconds;
        worldState.completedSimulationSteps += 1ULL;
        persistence_.committedSimulationEvents.push_back(CommittedSimulationEvent{stepStartSeconds, stepSeconds, true});

        dispatchPlanetRadiativeCoolingPass(commandBuffer, resources_, worldState, stepStartSeconds, stepSeconds);
        if (!persistence_.replayState.isActive) {
            dispatchSurfaceRadiativeCoolingPass(
                commandBuffer,
                resources_,
                worldState,
                worldState.surfaceAnchor,
                stepStartSeconds,
                stepSeconds
            );
        }
        remainingSeconds -= stepSeconds;
    }
}

std::uint32_t GpuSimulationEngine::dispatchOrbitalTimeWarpBudget(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double frameDeltaSeconds,
    std::uint32_t maxMacroStepsPerFrame
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr ||
        worldState.activeViewMode != engine::camera::ViewMode::OrbitalGlobe || maxMacroStepsPerFrame == 0U) {
        return 0U;
    }

    const auto& orbitConfig = worldState.planetConfiguration.astronomyConfiguration;
    if (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0) {
        worldState.pendingOrbitalWarpSeconds +=
            worldState.orbitalWarpRateSecondsPerRealSecond * std::clamp(frameDeltaSeconds, 0.0, 0.1);
    }

    if (worldState.pendingOrbitalWarpSeconds <= 1.0e-9) {
        return 0U;
    }
    // Commit any pending reset before encoding post-reset orbital warp passes on this command buffer (#91).
    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);

    // For continuous warp rates, hold sub-quantum fractional remainder in pendingOrbitalWarpSeconds so
    // every executed step is a fixed canonical quantum (100% FPS-independent determinism).
    const bool isContinuousWarp = (!worldState.isSimulationPaused && worldState.orbitalWarpRateSecondsPerRealSecond > 0.0);
    const double minimumContinuousQuantum =
        isContinuousWarp
            ? derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
                  orbitConfig, worldState.orbitalWarpRateSecondsPerRealSecond
              )
            : 0.0;

    std::uint32_t executedSteps = 0U;
    while (executedSteps < maxMacroStepsPerFrame && worldState.pendingOrbitalWarpSeconds > 1.0e-9) {
        if (isContinuousWarp && worldState.pendingOrbitalWarpSeconds < minimumContinuousQuantum - 1.0e-6) {
            break;
        }
        const double stepSeconds = isContinuousWarp
            ? minimumContinuousQuantum
            : derivean::simulation::astronomy::computeCanonicalMacroStepQuantumSeconds(
                  orbitConfig, worldState.pendingOrbitalWarpSeconds
              );
        if (stepSeconds <= 0.0) {
            break;
        }
        const double stepStartSeconds = worldState.elapsedSimulationSeconds;
        worldState.elapsedSimulationSeconds += stepSeconds;
        worldState.completedSimulationSteps += 1ULL;
        worldState.pendingOrbitalWarpSeconds = std::max(0.0, worldState.pendingOrbitalWarpSeconds - stepSeconds);

        dispatchPlanetRadiativeCoolingPass(commandBuffer, resources_, worldState, stepStartSeconds, stepSeconds);
        ++executedSteps;
    }

    if (executedSteps > 0U) {
        worldState.orbitalMacroEpoch += 1ULL;
        resources_.deferredPlanetReadbackRequested = true;
    }
    return executedSteps;
}

bool GpuSimulationEngine::downloadActiveSurfaceStates(
    std::vector<engine::gpu::GpuSurfaceCellState>& outStates
) const {
    return simulation::downloadActiveSurfaceStates(resources_, outStates);
}

bool GpuSimulationEngine::uploadSurfaceStatesBlocking(std::span<const engine::gpu::GpuSurfaceCellState> states) {
    return uploadActiveSurfaceStatesBlocking(resources_, states);
}

bool GpuSimulationEngine::downloadSurfaceBoundaryLedger(
    std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& outLedger
) const {
    return simulation::downloadSurfaceBoundaryLedger(resources_, outLedger);
}

bool GpuSimulationEngine::uploadSurfaceBoundaryLedgerBlocking(
    const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount>& ledger
) {
    return simulation::uploadSurfaceBoundaryLedgerBlocking(resources_, ledger);
}

bool GpuSimulationEngine::syncCurrentPlanetStateBlocking(engine::world::SimulationWorldState& worldState) {
    return simulation::syncCurrentPlanetStateBlocking(resources_, worldState);
}

std::size_t GpuSimulationEngine::retainedShiftHistoryBytes() const noexcept {
    return simulation::computeRetainedShiftHistoryBytes(persistence_);
}

void GpuSimulationEngine::dispatchFrameSimulation(
    SDL_GPUCommandBuffer* commandBuffer,
    engine::world::SimulationWorldState& worldState,
    double stepDeltaSeconds,
    const glm::vec3& cameraRayOriginMeters,
    const glm::vec3& cameraRayDirectionUnit,
    bool requestPlanetDiagnosticsReadback
) {
    if (resources_.gpuDevice == nullptr || commandBuffer == nullptr) {
        return;
    }

    applyPendingGpuResetsOnCommandBuffer(commandBuffer, resources_, persistence_, worldState);

    const bool activeSurfaceStale = (worldState.orbitalMacroEpoch != persistence_.activeSurfaceBufferMacroEpoch);
    if (activeSurfaceStale) {
        // Discard any pre-warp walking shift targeting a superseded surface buffer; returning to SurfaceVoxels
        // rebuilds the entire 4-domain surface directly from the evolved authoritative GPU planet (#87).
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
    } else if (!persistence_.replayState.isActive &&
               (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
                std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6)) {
        const double shiftEast = worldState.pendingGpuShiftEastMeters;
        const double shiftNorth = worldState.pendingGpuShiftNorthMeters;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;

        // Only stall for a blocking planet sync when Domain 3 actually shifts a column (every 64 m)
        // or after a macro time-warp, avoiding per-4 m GPU pipeline stalls during smooth walking/flight (#87).
        const double d3Spacing = static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[3]);
        const bool willShiftDomain3 =
            (std::abs(resources_.domainShiftRemainderEastMeters[3] + shiftEast) >= 0.5 * d3Spacing) ||
            (std::abs(resources_.domainShiftRemainderNorthMeters[3] + shiftNorth) >= 0.5 * d3Spacing);
        const bool hasUnsubmittedOnThisBuffer = (commandBuffer == resources_.activeRecordingCommandBuffer);
        const double readablePlanetElapsed = hasUnsubmittedOnThisBuffer
            ? resources_.preRecordPlanetElapsedSeconds
            : resources_.gpuPlanetCommittedElapsedSeconds;
        const std::uint64_t readablePlanetSteps = hasUnsubmittedOnThisBuffer
            ? resources_.preRecordPlanetStepCount
            : resources_.gpuPlanetCommittedStepCount;
        const bool planetSyncStale =
            std::abs(readablePlanetElapsed - worldState.lastSyncedPlanetTimeSeconds) > 1.0e-9 ||
            worldState.currentPlanetState.completedStepCount != readablePlanetSteps;
        if (willShiftDomain3 && planetSyncStale) {
            simulation::syncCurrentPlanetStateBlocking(resources_, worldState, commandBuffer);
        }

        const std::uint64_t shiftSnapshotEpoch = resolveCurrentPlanetSnapshotEpoch(persistence_, worldState);
        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor.anchorDirection
        );
        const engine::gpu::SurfacePlanetSpatialPatch shiftSpatialPatch =
            engine::gpu::sampleSurfacePlanetSpatialPatchAndCaptureVertices(
                worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
                worldState.surfaceAnchor, shiftSnapshotEpoch, persistence_.recordedPlanetCellSnapshots
            );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        const SurfaceAnchorInteriorColumn hostInteriorColumn =
            sampleAuthoritativeHostInteriorColumn(worldState, worldState.surfaceAnchor);
        uploadSurfaceAnchorInteriorWithinCommandBuffer(commandBuffer, resources_, hostInteriorColumn);
        const engine::gpu::GpuCrustReliefParams shiftCrustRelief =
            engine::gpu::buildSurfaceCrustReliefParams(worldState.planetConfiguration, worldState.surfaceAnchor);
        dispatchSurfaceShift(
            commandBuffer,
            resources_,
            shiftEast,
            shiftNorth,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            &shiftSpatialPatch,
            &shiftCrustRelief
        );
        recordActiveRegionShift(
            persistence_,
            worldState.surfaceAnchor,
            shiftEast,
            shiftNorth,
            fallbackState,
            anchorSample.specificEnthalpyEquivalentKelvin,
            anchorSample.fluidDepthMeters,
            hostInteriorColumn,
            true,
            shiftSnapshotEpoch,
            worldState.currentPlanetState.primaryFluidMaterial,
            shiftSpatialPatch.hasSpatialSamples,
            resources_.domainShiftRemainderEastMeters,
            resources_.domainShiftRemainderNorthMeters
        );
    }

    bool forcePlanetDiagnosticsReadback = requestPlanetDiagnosticsReadback;
    if (worldState.pendingRadiativeTimeJumpSeconds > 0.0) {
        const double jumpSeconds = worldState.pendingRadiativeTimeJumpSeconds;
        worldState.pendingRadiativeTimeJumpSeconds = 0.0;
        dispatchRadiativeTimeJump(commandBuffer, worldState, jumpSeconds);
        forcePlanetDiagnosticsReadback = true;
    }

    if (stepDeltaSeconds > 0.0) {
        const double stepStartSeconds = std::max(0.0, worldState.elapsedSimulationSeconds - stepDeltaSeconds);
        persistence_.committedSimulationEvents.push_back(CommittedSimulationEvent{stepStartSeconds, stepDeltaSeconds, false});
        dispatchPlanetContinuumStep(commandBuffer, resources_, worldState, stepStartSeconds, stepDeltaSeconds);
        if (!persistence_.replayState.isActive) {
            dispatchSurfacePhysicsSubsteps(
                commandBuffer, resources_, worldState, worldState.surfaceAnchor, stepStartSeconds, stepDeltaSeconds
            );
            // Apply live surface radiative + interior geothermal exchange synchronously inside each step with 48-bit
            // double-single precision (#84, #86, #93) — zero deferred 2-second batch shifting pre-jump heating.
            if (worldState.planetConfiguration.enableRadiativeCoolingToSpace ||
                worldState.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat) {
                dispatchSurfaceRadiativeCoolingPass(
                    commandBuffer,
                    resources_,
                    worldState,
                    worldState.surfaceAnchor,
                    stepStartSeconds,
                    stepDeltaSeconds
                );
            }
        }
    }

    if (persistence_.replayState.isActive) {
        advanceReplayBudgetOnCommandBuffer(
            commandBuffer, resources_, persistence_, worldState, persistence_.replayStepBudgetPerFrame
        );
    }

    dispatchSurfaceRaymarchProbe(commandBuffer, resources_, worldState, cameraRayOriginMeters, cameraRayDirectionUnit);

    // Non-dropping 4-slot probe ring: if the next slot is still in flight (>3 frames behind),
    // wait and harvest it before reusing its transfer buffer so probes NEVER drop at 120 FPS (#110).
    const std::uint32_t probeSlot = resources_.nextProbeBufferIndex;
    if (resources_.probeFences[probeSlot] != nullptr) {
        SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.probeFences[probeSlot], 1U);
        if (resources_.probeSequences[probeSlot] > resources_.publishedProbeSequence) {
            if (void* mappedProbe = SDL_MapGPUTransferBuffer(
                    resources_.gpuDevice, resources_.probeDownloadBuffers[probeSlot], false)) {
                std::memcpy(&resources_.latestProbeResult, mappedProbe, engine::gpu::kGpuSurfaceProbeGpuByteSize);
                SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.probeDownloadBuffers[probeSlot]);
                const auto& meta = resources_.probeSlotMeta[probeSlot];
                resources_.latestProbeResult.hasRayMetadata = true;
                resources_.latestProbeResult.probeAnchorGeneration = meta.anchorGeneration;
                resources_.latestProbeResult.probeRayOriginX = meta.rayOriginMeters.x;
                resources_.latestProbeResult.probeRayOriginY = meta.rayOriginMeters.y;
                resources_.latestProbeResult.probeRayOriginZ = meta.rayOriginMeters.z;
                resources_.latestProbeResult.probeRayDirX = meta.rayDirectionUnit.x;
                resources_.latestProbeResult.probeRayDirY = meta.rayDirectionUnit.y;
                resources_.latestProbeResult.probeRayDirZ = meta.rayDirectionUnit.z;
                resources_.publishedProbeSequence = resources_.probeSequences[probeSlot];
                worldState.latestSurfaceProbeResult = resources_.latestProbeResult;
            }
        }
        if (resources_.probeFences[probeSlot] != resources_.pendingPlanetReadbackFence) {
            SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.probeFences[probeSlot]);
        }
        resources_.probeFences[probeSlot] = nullptr;
        resources_.probeSequences[probeSlot] = 0ULL;
    }

    SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion probeSource{
        resources_.probeOutputBuffer,
        0U,
        static_cast<std::uint32_t>(engine::gpu::kGpuSurfaceProbeGpuByteSize)
    };
    SDL_GPUTransferBufferLocation probeDestination{resources_.probeDownloadBuffers[probeSlot], 0U};
    SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);
    resources_.probeSlotMeta[probeSlot] = ProbeSlotDispatchMetadata{
        worldState.surfaceAnchorGeneration,
        cameraRayOriginMeters,
        cameraRayDirectionUnit,
    };
    resources_.lastDispatchedProbeSlot = probeSlot;
    resources_.lastDispatchedIncludedProbe = true;
    resources_.nextProbeBufferIndex =
        static_cast<std::uint32_t>((probeSlot + 1U) % GpuSimulationResources::kProbeRingSlotCount);

    resources_.lastDispatchedIncludedPlanetSnapshot = false;
    const bool wantsPlanetReadback = forcePlanetDiagnosticsReadback || resources_.deferredPlanetReadbackRequested;
    if (wantsPlanetReadback) {
        if (resources_.pendingPlanetReadbackFence == nullptr) {
            const std::uint32_t planetBytes = resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
            const std::uint32_t mantleLayerBytes =
                resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
            SDL_GPUBufferRegion planetSource{resources_.planetCellStateBuffers[resources_.activePlanetBufferIndex], 0U, planetBytes};
            SDL_GPUTransferBufferLocation planetDestination{resources_.planetDownloadBuffer, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
            SDL_GPUBufferRegion mantleLayerSource{resources_.planetMantleLayerBuffers[resources_.activePlanetBufferIndex], 0U, mantleLayerBytes};
            SDL_GPUTransferBufferLocation mantleLayerDestination{resources_.planetMantleLayerDownloadBuffer, 0U};
            SDL_DownloadFromGPUBuffer(readbackCopyPass, &mantleLayerSource, &mantleLayerDestination);
            resources_.lastDispatchedIncludedPlanetSnapshot = true;
            resources_.deferredPlanetReadbackRequested = false;
            resources_.lastDispatchedPlanetReadbackElapsedSeconds = resources_.gpuPlanetCommittedElapsedSeconds;
            resources_.lastDispatchedPlanetReadbackStepCount = resources_.gpuPlanetCommittedStepCount;
            resources_.lastDispatchedPlanetReadbackGeneration = resources_.nextPlanetReadbackGeneration++;
        } else if (forcePlanetDiagnosticsReadback) {
            resources_.deferredPlanetReadbackRequested = true;
        }
    }
    SDL_EndGPUCopyPass(readbackCopyPass);
}

void GpuSimulationEngine::trackSubmittedFence(SDL_GPUFence* submittedFence, bool includedPlanetDiagnosticsCopy) noexcept {
    resources_.activeRecordingCommandBuffer = nullptr;
    if (submittedFence == nullptr) {
        resources_.lastDispatchedIncludedProbe = false;
        resources_.lastDispatchedIncludedPlanetSnapshot = false;
        return;
    }
    bool fenceOwned = false;
    if (resources_.lastDispatchedIncludedProbe) {
        const std::uint32_t slot = resources_.lastDispatchedProbeSlot;
        if (resources_.probeFences[slot] != nullptr &&
            resources_.probeFences[slot] != resources_.pendingPlanetReadbackFence) {
            SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.probeFences[slot]);
        }
        resources_.probeFences[slot] = submittedFence;
        resources_.probeSequences[slot] = resources_.nextProbeSequence++;
        fenceOwned = true;
    }
    resources_.lastDispatchedIncludedProbe = false;

    const bool recordedPlanetCopy =
        resources_.lastDispatchedIncludedPlanetSnapshot ||
        (includedPlanetDiagnosticsCopy && resources_.pendingPlanetReadbackFence == nullptr);
    if (recordedPlanetCopy && resources_.pendingPlanetReadbackFence == nullptr) {
        resources_.pendingPlanetReadbackFence = submittedFence;
        resources_.pendingPlanetReadbackElapsedSeconds = resources_.lastDispatchedPlanetReadbackElapsedSeconds;
        resources_.pendingPlanetReadbackStepCount = resources_.lastDispatchedPlanetReadbackStepCount;
        resources_.pendingPlanetReadbackGeneration = resources_.lastDispatchedPlanetReadbackGeneration;
        fenceOwned = true;
    }
    resources_.lastDispatchedIncludedPlanetSnapshot = false;

    if (!fenceOwned) {
        SDL_ReleaseGPUFence(resources_.gpuDevice, submittedFence);
    }
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    // Harvest every completed slot in the 4-slot probe ring in chronological order and publish
    // ONLY readbacks belonging to the current surfaceAnchorGeneration so a delayed pre-reanchor
    // readback can NEVER overwrite a freshly translated collision patch in the new anchor frame (#110 P1).
    std::uint64_t bestReadySequence = resources_.publishedProbeSequence;
    std::uint32_t bestReadySlot = static_cast<std::uint32_t>(GpuSimulationResources::kProbeRingSlotCount);
    std::uint64_t maxRetiredSequence = resources_.publishedProbeSequence;
    std::array<bool, GpuSimulationResources::kProbeRingSlotCount> readyMask{};

    for (std::uint32_t slot = 0U; slot < GpuSimulationResources::kProbeRingSlotCount; ++slot) {
        SDL_GPUFence* fence = resources_.probeFences[slot];
        if (fence == nullptr) {
            continue;
        }
        bool ready = false;
        if (waitForCompletion) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &fence, 1U);
            ready = true;
        } else {
            ready = SDL_QueryGPUFence(resources_.gpuDevice, fence);
        }
        if (ready) {
            readyMask[slot] = true;
            maxRetiredSequence = std::max(maxRetiredSequence, resources_.probeSequences[slot]);
            if (resources_.probeSlotMeta[slot].anchorGeneration == worldState.surfaceAnchorGeneration &&
                resources_.probeSequences[slot] > bestReadySequence) {
                bestReadySequence = resources_.probeSequences[slot];
                bestReadySlot = slot;
            }
        }
    }

    if (bestReadySlot < GpuSimulationResources::kProbeRingSlotCount) {
        if (void* mappedProbe = SDL_MapGPUTransferBuffer(
                resources_.gpuDevice, resources_.probeDownloadBuffers[bestReadySlot], false)) {
            std::memcpy(&resources_.latestProbeResult, mappedProbe, engine::gpu::kGpuSurfaceProbeGpuByteSize);
            SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.probeDownloadBuffers[bestReadySlot]);
            const auto& meta = resources_.probeSlotMeta[bestReadySlot];
            resources_.latestProbeResult.hasRayMetadata = true;
            resources_.latestProbeResult.probeAnchorGeneration = meta.anchorGeneration;
            resources_.latestProbeResult.probeRayOriginX = meta.rayOriginMeters.x;
            resources_.latestProbeResult.probeRayOriginY = meta.rayOriginMeters.y;
            resources_.latestProbeResult.probeRayOriginZ = meta.rayOriginMeters.z;
            resources_.latestProbeResult.probeRayDirX = meta.rayDirectionUnit.x;
            resources_.latestProbeResult.probeRayDirY = meta.rayDirectionUnit.y;
            resources_.latestProbeResult.probeRayDirZ = meta.rayDirectionUnit.z;
            resources_.publishedProbeSequence = maxRetiredSequence;
            worldState.latestSurfaceProbeResult = resources_.latestProbeResult;
            if (worldState.pendingCrosshairTeleport) {
                engine::player::completePendingCrosshairTeleport(worldState);
            }
        }
    } else if (maxRetiredSequence > resources_.publishedProbeSequence) {
        resources_.publishedProbeSequence = maxRetiredSequence;
    }

    for (std::uint32_t slot = 0U; slot < GpuSimulationResources::kProbeRingSlotCount; ++slot) {
        if (!readyMask[slot]) {
            continue;
        }
        SDL_GPUFence* fence = resources_.probeFences[slot];
        resources_.probeFences[slot] = nullptr;
        resources_.probeSequences[slot] = 0ULL;
        if (fence != nullptr && fence != resources_.pendingPlanetReadbackFence) {
            SDL_ReleaseGPUFence(resources_.gpuDevice, fence);
        }
    }

    if (resources_.pendingPlanetReadbackFence != nullptr) {
        // If a CPU world reset is already pending (#75), any in-flight or completed pre-reset GPU snapshot is
        // obsolete and must be retired without publishing stale bytes into the reset world state.
        if (worldState.requiresGpuPlanetReset) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            if (!isFenceReferencedByProbeRing(resources_, resources_.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
            resources_.publishedPlanetReadbackGeneration = resources_.nextPlanetReadbackGeneration++;
            return;
        }

        bool planetReady = false;
        if (waitForCompletion) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            planetReady = true;
        } else {
            planetReady = SDL_QueryGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
        }

        if (planetReady) {
            if (resources_.pendingPlanetReadbackGeneration > resources_.publishedPlanetReadbackGeneration) {
                const std::uint32_t planetBytes =
                    resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
                const std::uint32_t mantleLayerBytes =
                    resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
                if (void* mappedPlanet = SDL_MapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer, false)) {
                    std::memcpy(resources_.planetReadbackScratch.data(), mappedPlanet, planetBytes);
                    SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer);
                    if (void* mappedMantleLayer = SDL_MapGPUTransferBuffer(
                            resources_.gpuDevice, resources_.planetMantleLayerDownloadBuffer, false)) {
                        std::memcpy(resources_.planetMantleLayerReadbackScratch.data(), mappedMantleLayer, mantleLayerBytes);
                        SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.planetMantleLayerDownloadBuffer);
                    }
                    applyPlanetSnapshotToWorldState(
                        resources_,
                        worldState,
                        resources_.planetReadbackScratch,
                        resources_.planetMantleLayerReadbackScratch,
                        resources_.pendingPlanetReadbackElapsedSeconds,
                        resources_.pendingPlanetReadbackStepCount
                    );
                    resources_.publishedPlanetReadbackGeneration = resources_.pendingPlanetReadbackGeneration;
                }
            }
            if (!isFenceReferencedByProbeRing(resources_, resources_.pendingPlanetReadbackFence)) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
        }
    }
}

} // namespace derivean::render::simulation
