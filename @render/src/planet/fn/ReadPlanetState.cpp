#include "planet/fn/ReadPlanetState.hpp"
#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "planet/fn/TransferAtmosphereWaveSpeedTelemetry.hpp"
#include "planet/fn/TransferPlanetAtmosphereSnapshot.hpp"
#include "frame/fn/GpuSubmissionFences.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::render::simulation {

bool harvestCompletedPlanetReadback(
    GpuSimulationResources& resources,
    engine::world::SimulationWorldState& worldState,
    bool waitForCompletion
) {
    if (resources.gpuDevice == nullptr || resources.pendingPlanetReadbackFence == nullptr) {
        return false;
    }

    // If a CPU world reset is already pending (#75), any in-flight or completed pre-reset GPU snapshot is
    // obsolete and must be retired without publishing stale bytes into the reset world state.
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
        if (planetCellCount > 0U &&
            resources.planetReadbackScratch.size() >= planetCellCount &&
            resources.planetMantleLayerReadbackScratch.size() >= planetCellCount &&
            resources.planetAtmosphereReadbackScratch.size() >= planetCellCount &&
            copyDownloadedPlanetStateMantleAndAtmosphere(
                resources,
                resources.planetReadbackScratch.data(),
                planetCellByteCount,
                resources.planetMantleLayerReadbackScratch.data(),
                mantleLayerByteCount,
                resources.planetAtmosphereReadbackScratch.data(),
                atmosphereCellByteCount
            )) {
            const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
                resources.planetReadbackScratch.data(), planetCellCount
            };
            const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
                resources.planetMantleLayerReadbackScratch.data(), planetCellCount
            };
            const auto atmosphereSnapshot = std::span<const engine::gpu::GpuPlanetAtmosphereCellState>{
                resources.planetAtmosphereReadbackScratch.data(), planetCellCount
            };
            PlanetReadbackMetadata resolvedMetadata = resources.pendingPlanetReadback;
            if (resolvedMetadata.includesAtmospherePeakWaveSpeedTelemetry &&
                resolvedMetadata.atmosphereDynamicsSubstepDurationSeconds > 0.0) {
                const double downloadedPeakWaveSpeed =
                    readDownloadedAtmospherePeakWaveSpeedMetersPerSecond(resources);
                resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond = std::max(
                    resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond, downloadedPeakWaveSpeed
                );
            }
            if (applyPlanetSnapshotToWorldState(
                    worldState, planetCellSnapshot, mantleLayerSnapshot, atmosphereSnapshot, resolvedMetadata
                )) {
                resources.publishedPlanetReadbackGeneration = resources.pendingPlanetReadback.generation;
                refreshAtmosphereDynamicsSpeedBound(
                    resources, worldState,
                    std::max(
                        resources.observedGpuPeakAtmosphereWaveSpeedMetersPerSecond,
                        resolvedMetadata.observedPeakAtmosphereWaveSpeedMetersPerSecond
                    )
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

namespace {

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
    const std::size_t planetCellCount = resources.planetCellCount;
    if (resources.gpuDevice == nullptr ||
        planetCellCount == 0U ||
        resources.planetReadbackScratch.size() < planetCellCount ||
        resources.planetMantleLayerReadbackScratch.size() < planetCellCount ||
        resources.planetAtmosphereReadbackScratch.size() < planetCellCount ||
        residentPlanetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        residentAtmosphereBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetAtmosphereCellStateBuffers[residentAtmosphereBufferIndex] == nullptr ||
        resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr ||
        resources.planetAtmosphereDownloadBuffer == nullptr) {
        return false;
    }

    // Retire any earlier in-flight async planet readback before reusing planetDownloadBuffer (#75).
    // Waiting on its fence guarantees the GPU has finished any earlier copy into planetDownloadBuffer,
    // and clearing the pending fence ensures a later poll cannot publish stale metadata over newer bytes.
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
    if (!downloadPlanetStateMantleAndAtmosphereBlocking(
            resources,
            residentPlanetBufferIndex,
            residentAtmosphereBufferIndex,
            resources.planetReadbackScratch.data(),
            planetCellByteCount,
            resources.planetMantleLayerReadbackScratch.data(),
            mantleLayerByteCount,
            resources.planetAtmosphereReadbackScratch.data(),
            atmosphereCellByteCount
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    PlanetReadbackMetadata metadata = resolveBlockingPlanetReadbackMetadata(resources, hasUnsubmittedWritesOnCallerBuffer);
    if (!hasUnsubmittedWritesOnCallerBuffer &&
        resources.planetAtmospherePeakWaveSpeedTelemetryValid &&
        metadata.atmosphereDynamicsSubstepDurationSeconds > 0.0) {
        const double downloadedPeakWaveSpeed = downloadAtmospherePeakWaveSpeedBlocking(resources);
        metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond = std::max(
            metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond, downloadedPeakWaveSpeed
        );
    }

    const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
        resources.planetReadbackScratch.data(), planetCellCount
    };
    const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
        resources.planetMantleLayerReadbackScratch.data(), planetCellCount
    };
    const auto atmosphereSnapshot = std::span<const engine::gpu::GpuPlanetAtmosphereCellState>{
        resources.planetAtmosphereReadbackScratch.data(), planetCellCount
    };
    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer, never
    // with metadata from unsubmitted compute passes recorded on an open command buffer (#87).
    if (!applyPlanetSnapshotToWorldState(
            worldState,
            planetCellSnapshot,
            mantleLayerSnapshot,
            atmosphereSnapshot,
            metadata
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    if (!hasUnsubmittedWritesOnCallerBuffer) {
        resources.activeRecordingCommandBuffer = nullptr;
        resources.protectedPreRecordPlanetBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
        resources.protectedPreRecordPlanetAtmosphereBufferIndex = GpuSimulationResources::kPlanetBufferSlotCount;
        refreshAtmosphereDynamicsSpeedBound(
            resources, worldState, metadata.observedPeakAtmosphereWaveSpeedMetersPerSecond
        );
    }
    const std::uint64_t synchronizedGeneration = resources.nextPlanetReadbackGeneration++;
    resources.publishedPlanetReadbackGeneration = synchronizedGeneration;
    return true;
}

} // namespace derivean::render::simulation
