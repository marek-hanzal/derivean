#include "simulation/service/GpuSimulationEngine.hpp"

#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"

#include <cmath>
#include <cstring>

namespace derivean::render::simulation {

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
    const double jumpStartSeconds = worldState.elapsedSimulationSeconds;
    worldState.elapsedSimulationSeconds += jumpDeltaSeconds;
    worldState.completedSimulationSteps += 1ULL;
    persistence_.committedSimulationEvents.push_back(CommittedSimulationEvent{jumpStartSeconds, jumpDeltaSeconds, true});

    dispatchPlanetRadiativeCoolingPass(commandBuffer, resources_, worldState, jumpStartSeconds, jumpDeltaSeconds);
    if (!persistence_.replayState.isActive) {
        dispatchSurfaceRadiativeCoolingPass(commandBuffer, resources_, worldState, jumpStartSeconds, jumpDeltaSeconds);
    }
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

    if (worldState.requiresGpuPlanetReset) {
        if (resources_.pendingPlanetReadbackFence != nullptr) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            if (resources_.pendingPlanetReadbackFence != resources_.pendingProbeFence) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
        }
        resources_.publishedPlanetReadbackGeneration = resources_.nextPlanetReadbackGeneration++;
        // Guarantee planet reset and any subsequent surface reset consume the exact same initial epoch (#75).
        worldState.currentPlanetState = worldState.initialPlanetState;
        worldState.lastSyncedPlanetTimeSeconds = worldState.initialPlanetState.elapsedTimeSeconds;

        const auto resetPlanetStates = engine::gpu::buildGpuPlanetInitialCellStates(worldState.initialPlanetState);
        uploadBufferWithinCommandBuffer(
            resources_.gpuDevice, commandBuffer,
            resources_.planetCellStateBuffers[resources_.activePlanetBufferIndex],
            resources_.planetUploadStagingBuffer,
            resetPlanetStates.data(),
            static_cast<std::uint32_t>(resetPlanetStates.size() * sizeof(engine::gpu::GpuPlanetCellState))
        );
        resetSurfaceRegionPersistence(persistence_, worldState, true);
        worldState.requiresGpuPlanetReset = false;
    }

    if (worldState.requiresGpuSurfaceReset) {
        const auto resetSurfaceStates = engine::gpu::buildGpuInitialSurfaceDomains(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor, worldState.elapsedSimulationSeconds, *worldState.performanceThreadPool
        );
        uploadBufferWithinCommandBuffer(
            resources_.gpuDevice, commandBuffer,
            resources_.surfaceCellStateBuffers[resources_.activeSurfaceBufferIndex],
            resources_.surfaceUploadStagingBuffer,
            resetSurfaceStates.data(),
            static_cast<std::uint32_t>(resetSurfaceStates.size() * sizeof(engine::gpu::GpuSurfaceCellState))
        );
        const std::array<SurfaceDomainLedgerEntry, engine::gpu::gpuSurfaceDomainCount> zeroLedger{};
        uploadBufferWithinCommandBuffer(
            resources_.gpuDevice, commandBuffer,
            resources_.domainBoundaryLedgerBuffer, resources_.ledgerUploadStagingBuffer,
            zeroLedger.data(), static_cast<std::uint32_t>(zeroLedger.size() * sizeof(SurfaceDomainLedgerEntry))
        );
        resources_.domainShiftRemainderEastMeters.fill(0.0);
        resources_.domainShiftRemainderNorthMeters.fill(0.0);
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;
        resetSurfaceRegionPersistence(persistence_, worldState, false);
        worldState.requiresGpuSurfaceReset = false;
    }

    if (!persistence_.replayState.isActive &&
        (std::abs(worldState.pendingGpuShiftEastMeters) > 1.0e-6 ||
         std::abs(worldState.pendingGpuShiftNorthMeters) > 1.0e-6)) {
        const double shiftEast = worldState.pendingGpuShiftEastMeters;
        const double shiftNorth = worldState.pendingGpuShiftNorthMeters;
        worldState.pendingGpuShiftEastMeters = 0.0;
        worldState.pendingGpuShiftNorthMeters = 0.0;

        const auto anchorSample = derivean::simulation::planet::samplePlanetContinuousAtDirection(
            worldState.planetGrid, worldState.planetConfiguration, worldState.currentPlanetState,
            worldState.surfaceAnchor.anchorDirection
        );
        const glm::vec4 fallbackState{
            0.0f,
            static_cast<float>(anchorSample.specificEnthalpyEquivalentKelvin),
            static_cast<float>(derivean::simulation::material::computeGpuMaterialTableIndex(worldState.currentPlanetState.primaryFluidMaterial)),
            static_cast<float>(anchorSample.bedrockElevationMeters),
        };
        dispatchSurfaceShift(commandBuffer, resources_, shiftEast, shiftNorth, fallbackState);
        recordActiveRegionShift(persistence_, worldState.surfaceAnchor, shiftEast, shiftNorth, fallbackState);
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
            dispatchSurfacePhysicsSubsteps(commandBuffer, resources_, worldState, stepStartSeconds, stepDeltaSeconds);
        }
        if (worldState.planetConfiguration.enableRadiativeCoolingToSpace) {
            persistence_.accumulatedSurfaceRadiationSeconds += stepDeltaSeconds;
            if (persistence_.accumulatedSurfaceRadiationSeconds >= 2.0) {
                const double radiationDelta = persistence_.accumulatedSurfaceRadiationSeconds;
                const double radiationStartSeconds = std::max(0.0, worldState.elapsedSimulationSeconds - radiationDelta);
                persistence_.accumulatedSurfaceRadiationSeconds = 0.0;
                persistence_.committedSimulationEvents.push_back(CommittedSimulationEvent{radiationStartSeconds, radiationDelta, true});
                if (!persistence_.replayState.isActive) {
                    dispatchSurfaceRadiativeCoolingPass(commandBuffer, resources_, worldState, radiationStartSeconds, radiationDelta);
                }
            }
        }
    }

    if (persistence_.replayState.isActive) {
        advanceReplayBudgetOnCommandBuffer(
            commandBuffer, resources_, persistence_, worldState, persistence_.replayStepBudgetPerFrame
        );
    }

    dispatchSurfaceRaymarchProbe(commandBuffer, resources_, worldState, cameraRayOriginMeters, cameraRayDirectionUnit);

    SDL_GPUCopyPass* readbackCopyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUBufferRegion probeSource{resources_.probeOutputBuffer, 0U, static_cast<std::uint32_t>(sizeof(engine::gpu::GpuSurfaceProbeResult))};
    SDL_GPUTransferBufferLocation probeDestination{resources_.probeDownloadBuffers[resources_.nextProbeBufferIndex], 0U};
    SDL_DownloadFromGPUBuffer(readbackCopyPass, &probeSource, &probeDestination);

    resources_.lastDispatchedIncludedPlanetSnapshot = false;
    if (forcePlanetDiagnosticsReadback && resources_.pendingPlanetReadbackFence == nullptr) {
        const std::uint32_t planetBytes = resources_.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
        SDL_GPUBufferRegion planetSource{resources_.planetCellStateBuffers[resources_.activePlanetBufferIndex], 0U, planetBytes};
        SDL_GPUTransferBufferLocation planetDestination{resources_.planetDownloadBuffer, 0U};
        SDL_DownloadFromGPUBuffer(readbackCopyPass, &planetSource, &planetDestination);
        resources_.lastDispatchedIncludedPlanetSnapshot = true;
        resources_.lastDispatchedPlanetReadbackElapsedSeconds = worldState.elapsedSimulationSeconds;
        resources_.lastDispatchedPlanetReadbackStepCount = worldState.completedSimulationSteps;
        resources_.lastDispatchedPlanetReadbackGeneration = resources_.nextPlanetReadbackGeneration++;
    }
    SDL_EndGPUCopyPass(readbackCopyPass);
}

void GpuSimulationEngine::trackSubmittedFence(SDL_GPUFence* submittedFence, bool includedPlanetDiagnosticsCopy) noexcept {
    if (submittedFence == nullptr) {
        return;
    }
    // Retain any in-flight planet readback fence independently of newer probe-only frames (#75).
    if (resources_.pendingProbeFence != nullptr &&
        resources_.pendingProbeFence != resources_.pendingPlanetReadbackFence) {
        SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingProbeFence);
    }
    resources_.pendingProbeFence = submittedFence;
    resources_.pendingProbeBufferIndex = resources_.nextProbeBufferIndex;
    resources_.nextProbeBufferIndex = 1U - resources_.nextProbeBufferIndex;

    const bool recordedPlanetCopy =
        resources_.lastDispatchedIncludedPlanetSnapshot ||
        (includedPlanetDiagnosticsCopy && resources_.pendingPlanetReadbackFence == nullptr);
    if (recordedPlanetCopy && resources_.pendingPlanetReadbackFence == nullptr) {
        resources_.pendingPlanetReadbackFence = submittedFence;
        resources_.pendingPlanetReadbackElapsedSeconds = resources_.lastDispatchedPlanetReadbackElapsedSeconds;
        resources_.pendingPlanetReadbackStepCount = resources_.lastDispatchedPlanetReadbackStepCount;
        resources_.pendingPlanetReadbackGeneration = resources_.lastDispatchedPlanetReadbackGeneration;
    }
    resources_.lastDispatchedIncludedPlanetSnapshot = false;
}

void GpuSimulationEngine::pollCompletedReadbacks(engine::world::SimulationWorldState& worldState, bool waitForCompletion) {
    if (resources_.gpuDevice == nullptr) {
        return;
    }

    if (resources_.pendingProbeFence != nullptr) {
        bool probeReady = false;
        if (waitForCompletion) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingProbeFence, 1U);
            probeReady = true;
        } else {
            probeReady = SDL_QueryGPUFence(resources_.gpuDevice, resources_.pendingProbeFence);
        }

        if (probeReady) {
            if (void* mappedProbe = SDL_MapGPUTransferBuffer(
                    resources_.gpuDevice, resources_.probeDownloadBuffers[resources_.pendingProbeBufferIndex], false)) {
                std::memcpy(&resources_.latestProbeResult, mappedProbe, sizeof(engine::gpu::GpuSurfaceProbeResult));
                SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.probeDownloadBuffers[resources_.pendingProbeBufferIndex]);
            }
            if (resources_.pendingProbeFence != resources_.pendingPlanetReadbackFence) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingProbeFence);
            }
            resources_.pendingProbeFence = nullptr;
        }
    }

    if (resources_.pendingPlanetReadbackFence != nullptr) {
        // If a CPU world reset is already pending (#75), any in-flight or completed pre-reset GPU snapshot is
        // obsolete and must be retired without publishing stale bytes into the reset world state.
        if (worldState.requiresGpuPlanetReset) {
            SDL_WaitForGPUFences(resources_.gpuDevice, true, &resources_.pendingPlanetReadbackFence, 1U);
            if (resources_.pendingPlanetReadbackFence != resources_.pendingProbeFence) {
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
                if (void* mappedPlanet = SDL_MapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer, false)) {
                    std::memcpy(resources_.planetReadbackScratch.data(), mappedPlanet, planetBytes);
                    SDL_UnmapGPUTransferBuffer(resources_.gpuDevice, resources_.planetDownloadBuffer);
                    applyPlanetSnapshotToWorldState(
                        resources_,
                        worldState,
                        resources_.planetReadbackScratch,
                        resources_.pendingPlanetReadbackElapsedSeconds,
                        resources_.pendingPlanetReadbackStepCount
                    );
                    resources_.publishedPlanetReadbackGeneration = resources_.pendingPlanetReadbackGeneration;
                }
            }
            if (resources_.pendingPlanetReadbackFence != resources_.pendingProbeFence) {
                SDL_ReleaseGPUFence(resources_.gpuDevice, resources_.pendingPlanetReadbackFence);
            }
            resources_.pendingPlanetReadbackFence = nullptr;
            resources_.pendingPlanetReadbackGeneration = 0ULL;
        }
    }
}

} // namespace derivean::render::simulation
