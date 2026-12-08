#include "planet/fn/ReadPlanetState.hpp"
#include "planet/fn/ApplyPlanetSnapshot.hpp"
#include "planet/fn/TransferPlanetSnapshot.hpp"
#include "simulation/fn/GpuSubmissionFences.hpp"
#include "time/fn/SimulationClockOperations.hpp"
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
        if (planetCellCount > 0U &&
            resources.planetReadbackScratch.size() >= planetCellCount &&
            resources.planetMantleLayerReadbackScratch.size() >= planetCellCount &&
            copyDownloadedPlanetStateAndMantle(
                resources,
                resources.planetReadbackScratch.data(),
                planetCellByteCount,
                resources.planetMantleLayerReadbackScratch.data(),
                mantleLayerByteCount
            )) {
            const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
                resources.planetReadbackScratch.data(), planetCellCount
            };
            const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
                resources.planetMantleLayerReadbackScratch.data(), planetCellCount
            };
            if (applyPlanetSnapshotToWorldState(
                    worldState,
                    planetCellSnapshot,
                    mantleLayerSnapshot,
                    resources.pendingPlanetReadback
                )) {
                resources.publishedPlanetReadbackGeneration = resources.pendingPlanetReadback.generation;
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
        };
    }
    return {
        resolveSynchronizedSimulationClock(resources.gpuPlanetCommittedClock, resources.gpuPlanetCommittedElapsedSeconds),
        resources.gpuPlanetCommittedStepCount,
        resources.planetContinuumStepDurationSeconds,
    };
}

} // namespace

bool hasCurrentPlanetSnapshot(
    const GpuSimulationResources& resources,
    const engine::world::SimulationWorldState& worldState,
    SDL_GPUCommandBuffer* unsubmittedCommandBuffer
) noexcept {
    using namespace derivean::simulation::time;
    const auto metadata = resolveBlockingPlanetReadbackMetadata(
        resources, hasUnsubmittedPlanetWrites(resources, unsubmittedCommandBuffer)
    );
    const auto synchronizedClock = resolveSynchronizedSimulationClock(
        worldState.lastSynchronizedPlanetClock, worldState.lastSyncedPlanetTimeSeconds
    );
    return worldState.currentPlanetState.completedStepCount == metadata.completedStepCount &&
        std::abs(computeSimulationClockDifferenceSeconds(metadata.elapsedClock, synchronizedClock)) <= 1.0e-9;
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
    const std::size_t planetCellCount = resources.planetCellCount;
    if (resources.gpuDevice == nullptr ||
        planetCellCount == 0U ||
        resources.planetReadbackScratch.size() < planetCellCount ||
        resources.planetMantleLayerReadbackScratch.size() < planetCellCount ||
        residentPlanetBufferIndex >= GpuSimulationResources::kPlanetBufferSlotCount ||
        resources.planetCellStateBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetMantleLayerBuffers[residentPlanetBufferIndex] == nullptr ||
        resources.planetDownloadBuffer == nullptr ||
        resources.planetMantleLayerDownloadBuffer == nullptr) {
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
    if (!downloadPlanetStateAndMantleBlocking(
            resources,
            residentPlanetBufferIndex,
            resources.planetReadbackScratch.data(),
            planetCellByteCount,
            resources.planetMantleLayerReadbackScratch.data(),
            mantleLayerByteCount
        )) {
        if (retiredPendingAsynchronousReadback) {
            resources.deferredPlanetReadbackRequested = true;
        }
        return false;
    }
    const auto metadata = resolveBlockingPlanetReadbackMetadata(resources, hasUnsubmittedWritesOnCallerBuffer);

    const auto planetCellSnapshot = std::span<const engine::gpu::GpuPlanetCellState>{
        resources.planetReadbackScratch.data(), planetCellCount
    };
    const auto mantleLayerSnapshot = std::span<const engine::gpu::GpuPlanetMantleLayerState>{
        resources.planetMantleLayerReadbackScratch.data(), planetCellCount
    };
    // Stamp strictly with the epoch actually submitted and resident in the GPU planet buffer, never
    // with metadata from unsubmitted compute passes recorded on an open command buffer (#87).
    if (!applyPlanetSnapshotToWorldState(
            worldState,
            planetCellSnapshot,
            mantleLayerSnapshot,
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
    }
    const std::uint64_t synchronizedGeneration = resources.nextPlanetReadbackGeneration++;
    resources.publishedPlanetReadbackGeneration = synchronizedGeneration;
    return true;
}

} // namespace derivean::render::simulation
