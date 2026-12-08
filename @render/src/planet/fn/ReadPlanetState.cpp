#include "planet/fn/ReadPlanetState.hpp"
#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "planet/fn/AtmosphereTracerMacroGuard.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"
#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"
#include "planet/fn/TransferPlanetAtmosphereTracerSnapshot.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::render::simulation {

namespace {

bool applyScratchSnapshotsToWorldState(
    const GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    const PlanetReadbackMetadata& metadata
) {
    const std::size_t cellCount = resources.planetCellCount;
    return applyPlanetSnapshotToWorldState(
        worldState,
        std::span<const engine::gpu::GpuPlanetCellState>{resources.planetReadbackScratch.data(), cellCount},
        std::span<const engine::gpu::GpuPlanetMantleLayerState>{resources.planetMantleLayerReadbackScratch.data(), cellCount},
        std::span<const engine::gpu::GpuPlanetAtmosphereCellState>{resources.planetAtmosphereReadbackScratch.data(), cellCount},
        std::span<const engine::gpu::GpuPlanetAtmosphereTracerCellState>{resources.planetAtmosphereTracerReadbackScratch.data(), cellCount},
        metadata
    );
}

bool hasUnsubmittedPlanetWrites(
    const GpuSimulationResources& resources,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) noexcept {
    return unsubmittedCommandBuffer != nullptr && unsubmittedCommandBuffer == resources.activeRecordingCommandBuffer;
}

PlanetReadbackMetadata resolveBlockingPlanetReadbackMetadata(
    const GpuSimulationResources& resources,
    bool hasUnsubmittedWrites
) noexcept {
    using derivean::simulation::time::resolveSynchronizedSimulationClock;
    if (hasUnsubmittedWrites) {
        return {
            resolveSynchronizedSimulationClock(resources.preRecordPlanetClock, resources.preRecordPlanetElapsedSeconds),
            resources.preRecordPlanetStepCount,
            resources.preRecordPlanetContinuumStepDurationSeconds,
            resources.preRecordAtmosphereDynamicsSubstepDurationSeconds,
            resources.preRecordObservedGpuPeakAtmosphereWaveSpeedMetersPerSecond,
        };
    }
    return {
        resolveSynchronizedSimulationClock(resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds),
        resources.gpuPlanetCommittedStepCount,
        resources.planetContinuumStepDurationSeconds,
        resources.planetAtmosphereDynamicsSubstepDurationSeconds,
        resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond,
    };
}

} // namespace

bool harvestCompletedPlanetReadback(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
) {
    if (resources.gpuDevice == nullptr || resources.pendingPlanetReadbackFence == nullptr) {
        return false;
    }

    // Retire obsolete pre-reset GPU snapshots without publishing stale bytes over a pending CPU reset (#75).
    if (worldState.requiresGpuPlanetReset) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        retirePlanetReadbackFence(resources);
        resources.publishedPlanetReadbackGeneration = resources.nextPlanetReadbackGeneration++;
        return false;
    }

    bool planetReadbackReady = false;
    if (waitForCompletion) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        planetReadbackReady = true;
    } else {
        planetReadbackReady = SDL_QueryGPUFence(resources.gpuDevice, resources.pendingPlanetReadbackFence);
    }

    if (!planetReadbackReady) {
        return false;
    }

    bool publishedSnapshot = false;
    if (resources.pendingPlanetReadback.generation > resources.publishedPlanetReadbackGeneration) {
        const std::size_t planetCellCount = resources.planetCellCount;
        const std::uint32_t planetCellByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
        const std::uint32_t mantleLayerByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
        const std::uint32_t atmosphereCellByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereCellState));
        const std::uint32_t tracerCellByteCount =
            resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState));
        if (planetCellCount > 0U &&
            resources.planetReadbackScratch.size() >= planetCellCount &&
            resources.planetMantleLayerReadbackScratch.size() >= planetCellCount &&
            resources.planetAtmosphereReadbackScratch.size() >= planetCellCount &&
            resources.planetAtmosphereTracerReadbackScratch.size() >= planetCellCount &&
            copyDownloadedPlanetStateMantleAndAtmosphere(
                resources,
                resources.planetReadbackScratch.data(), planetCellByteCount,
                resources.planetMantleLayerReadbackScratch.data(), mantleLayerByteCount,
                resources.planetAtmosphereReadbackScratch.data(), atmosphereCellByteCount
            ) &&
            copyDownloadedPlanetAtmosphereTracerState(
                resources, resources.planetAtmosphereTracerReadbackScratch.data(), tracerCellByteCount
            )) {
            PlanetReadbackMetadata resolvedMetadata = resources.pendingPlanetReadback;
            if (resolvedMetadata.includesAtmospherePeakWaveSpeedTelemetry &&
                resolvedMetadata.atmosphereDynamicsSubstepDurationSeconds > 0.0) {
                resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond =
                    readDownloadedAtmospherePeakWaveSpeedMetersPerSecond(resources);
            } else {
                resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
            }
            if (applyScratchSnapshotsToWorldState(resources, worldState, resolvedMetadata)) {
                resources.publishedPlanetReadbackGeneration = resources.pendingPlanetReadback.generation;
                refreshAtmosphereDynamicsSpeedBound(
                    resources, worldState, resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond
                );
                synchronizeActiveAtmosphereTracerFlagAfterReadback(
                    resources, worldState.latestPlanetDiagnostics.hasActiveAirborneOrPendingAtmosphereTracer, false
                );
                publishedSnapshot = true;
            }
        }
        if (!publishedSnapshot) {
            // Queue a clean retry on the next frame instead of leaving published state stale (#142).
            resources.deferredPlanetReadbackRequested = true;
        }
    }

    retirePlanetReadbackFence(resources);
    return publishedSnapshot;
}

bool syncCurrentPlanetStateBlocking(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) {
    const bool hasUnsubmittedWritesOnCallerBuffer = hasUnsubmittedPlanetWrites(resources, unsubmittedCommandBuffer);
    const std::uint32_t residentPlanetBufferIndex = hasUnsubmittedWritesOnCallerBuffer
        ? resources.protectedPreRecordPlanetBufferIndex
        : resources.activePlanetBufferIndex;
    const std::uint32_t residentAtmosphereBufferIndex = hasUnsubmittedWritesOnCallerBuffer
        ? resources.protectedPreRecordPlanetAtmosphereBufferIndex
        : resources.activePlanetAtmosphereBufferIndex;
    const std::uint32_t residentAtmosphereTracerBufferIndex = hasUnsubmittedWritesOnCallerBuffer
        ? resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex
        : resources.activePlanetAtmosphereTracerBufferIndex;
    const std::size_t planetCellCount = resources.planetCellCount;
    if (resources.gpuDevice == nullptr ||
        planetCellCount == 0U ||
        resources.planetReadbackScratch.size() < planetCellCount ||
        resources.planetMantleLayerReadbackScratch.size() < planetCellCount ||
        resources.planetAtmosphereReadbackScratch.size() < planetCellCount ||
        resources.planetAtmosphereTracerReadbackScratch.size() < planetCellCount ||
        residentPlanetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        residentAtmosphereBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        residentAtmosphereTracerBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetAtmosphereCellStateBuffers[residentAtmosphereBufferIndex] == nullptr ||
        resources.planetAtmosphereTracerCellStateBuffers[residentAtmosphereTracerBufferIndex] == nullptr ||
        resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr ||
        resources.planetAtmosphereDownloadBuffer == nullptr ||
        resources.planetAtmosphereTracerDownloadBuffer == nullptr) {
        return false;
    }

    // Retire any earlier in-flight async planet readback before reusing download buffers (#75).
    bool retiredPendingAsynchronousReadback = false;
    if (resources.pendingPlanetReadbackFence != nullptr) {
        retiredPendingAsynchronousReadback = true;
        SDL_WaitForGPUFences(resources.gpuDevice, true, &resources.pendingPlanetReadbackFence, 1U);
        retirePlanetReadbackFence(resources);
    }

    const std::uint32_t planetCellByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetCellState));
    const std::uint32_t mantleLayerByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetMantleLayerState));
    const std::uint32_t atmosphereCellByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereCellState));
    const std::uint32_t tracerCellByteCount =
        resources.planetCellCount * static_cast<std::uint32_t>(sizeof(engine::gpu::GpuPlanetAtmosphereTracerCellState));
    if (!downloadPlanetStateMantleAndAtmosphereBlocking(
            resources, residentPlanetBufferIndex, residentAtmosphereBufferIndex,
            resources.planetReadbackScratch.data(), planetCellByteCount,
            resources.planetMantleLayerReadbackScratch.data(), mantleLayerByteCount,
            resources.planetAtmosphereReadbackScratch.data(), atmosphereCellByteCount
        ) ||
        !downloadPlanetAtmosphereTracerStateBlocking(
            resources, residentAtmosphereTracerBufferIndex,
            resources.planetAtmosphereTracerReadbackScratch.data(), tracerCellByteCount
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    PlanetReadbackMetadata metadata = resolveBlockingPlanetReadbackMetadata(resources, hasUnsubmittedWritesOnCallerBuffer);
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        if (resources.planetAtmospherePeakWaveSpeedTelemetryValid &&
            metadata.atmosphereDynamicsSubstepDurationSeconds > 0.0) {
            metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond =
                downloadAtmospherePeakWaveSpeedBlocking(resources);
        } else {
            metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond = 0.0;
        }
    }

    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer (#87).
    if (!applyScratchSnapshotsToWorldState(resources, worldState, metadata)) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
        resources.protectedPreRecordPlanetAtmosphereBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
        resources.protectedPreRecordPlanetAtmosphereTracerBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
        refreshAtmosphereDynamicsSpeedBound(
            resources, worldState, metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond
        );
        synchronizeActiveAtmosphereTracerFlagAfterReadback(
            resources, worldState.latestPlanetDiagnostics.hasActiveAirborneOrPendingAtmosphereTracer, true
        );
    }
    const std::uint64_t synchronizedGeneration = resources.nextPlanetReadbackGeneration++;
    resources.publishedPlanetReadbackGeneration = synchronizedGeneration;
    return true;
}

} // namespace derivean::render::simulation
