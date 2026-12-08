#include "frame/fn/GpuSubmissionFences.hpp"

#include "replay/fn/SurfaceRegionReplay.hpp"
#include "replay/service/ReplayFenceTimingObserver.hpp"
#include "gpu/type/GpuSimulationResources.hpp"

#include <array>
#include <chrono>
#include <utility>

namespace derivean::render::simulation {

namespace {

std::uint64_t currentSteadyClockNanosecondsNow() noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
}

void queueRetiredSubmissionFence(GpuSimulationResources& resources, SDL_GPUFence* retiredFence) noexcept {
    auto& pendingFences = resources.pendingRetiredSubmissionFences;
    pendingFences.push_back(retiredFence);
    if (pendingFences.size() > GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences) {
        const std::size_t excessFenceCount =
            pendingFences.size() - GpuSimulationResources::kMaximumInFlightRetiredSubmissionFences;
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            pendingFences.data(),
            static_cast<std::uint32_t>(excessFenceCount)
        );
        for (std::size_t fenceIndex = 0U; fenceIndex < excessFenceCount; ++fenceIndex) {
            SDL_ReleaseGPUFence(resources.gpuDevice, pendingFences[fenceIndex]);
        }
        pendingFences.erase(
            pendingFences.begin(),
            pendingFences.begin() + static_cast<std::ptrdiff_t>(excessFenceCount)
        );
    }
}

} // namespace

void retireCompletedSubmissionFences(
    GpuSimulationResources& resources,
    bool waitForAll
) noexcept {
    if (resources.gpuDevice == nullptr || resources.pendingRetiredSubmissionFences.empty()) {
        return;
    }
    auto& pendingFences = resources.pendingRetiredSubmissionFences;
    if (waitForAll) {
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            pendingFences.data(),
            static_cast<std::uint32_t>(pendingFences.size())
        );
        for (SDL_GPUFence* completedFence : pendingFences) {
            if (completedFence != nullptr) {
                SDL_ReleaseGPUFence(resources.gpuDevice, completedFence);
            }
        }
        pendingFences.clear();
        return;
    }

    constexpr std::size_t kCompletedBatchCapacity = 32U;
    std::array<SDL_GPUFence*, kCompletedBatchCapacity> completedBatch{};
    std::size_t completedBatchCount = 0U;
    auto flushCompletedBatch = [&]() noexcept {
        if (completedBatchCount == 0U) {
            return;
        }
        // Wait on already-signaled fences (zero GPU stall) so SDL3 D3D12 purges completed
        // command buffers from submittedCommandBuffers before returning fences to availableFences (#107).
        SDL_WaitForGPUFences(
            resources.gpuDevice,
            true,
            completedBatch.data(),
            static_cast<std::uint32_t>(completedBatchCount)
        );
        for (std::size_t batchIndex = 0U; batchIndex < completedBatchCount; ++batchIndex) {
            SDL_ReleaseGPUFence(resources.gpuDevice, completedBatch[batchIndex]);
        }
        completedBatchCount = 0U;
    };

    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < pendingFences.size(); ++readIndex) {
        SDL_GPUFence* candidateFence = pendingFences[readIndex];
        if (candidateFence == nullptr) {
            continue;
        }
        if (SDL_QueryGPUFence(resources.gpuDevice, candidateFence)) {
            completedBatch[completedBatchCount++] = candidateFence;
            if (completedBatchCount == kCompletedBatchCapacity) {
                flushCompletedBatch();
            }
        } else {
            pendingFences[writeIndex++] = candidateFence;
        }
    }
    pendingFences.resize(writeIndex);
    flushCompletedBatch();
}

void enqueueOrReleaseRetiredSubmissionFence(
    GpuSimulationResources& resources,
    SDL_GPUFence* retiredFence
) noexcept {
    if (resources.gpuDevice == nullptr || retiredFence == nullptr) {
        return;
    }
    if (SDL_QueryGPUFence(resources.gpuDevice, retiredFence)) {
        SDL_WaitForGPUFences(resources.gpuDevice, true, &retiredFence, 1U);
        SDL_ReleaseGPUFence(resources.gpuDevice, retiredFence);
        return;
    }
    queueRetiredSubmissionFence(resources, retiredFence);
}

void harvestCompletedReplayTimingSubmissions(
    GpuSimulationResources& resources,
    SurfaceRegionPersistenceState& persistence,
    ReplayFenceTimingObserver* replayTimingObserver,
    bool waitForCompletion
) noexcept {
    if (resources.gpuDevice == nullptr || resources.pendingReplayTimingSubmissions.empty()) {
        return;
    }
    auto& pendingSubmissions = resources.pendingReplayTimingSubmissions;
    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 0U; readIndex < pendingSubmissions.size(); ++readIndex) {
        PendingReplayTimingSubmission entry = pendingSubmissions[readIndex];
        if (entry.submissionFence == nullptr) {
            continue;
        }
        std::uint64_t completionNanoseconds = 0ULL;
        ObservedFenceCompletionStatus completionStatus = ObservedFenceCompletionStatus::InFlight;
        if (replayTimingObserver != nullptr) {
            completionStatus = replayTimingObserver->tryConsumeCompletionStatus(
                entry.submissionFence,
                waitForCompletion,
                completionNanoseconds
            );
        } else if (SDL_QueryGPUFence(resources.gpuDevice, entry.submissionFence)) {
            // Without an observer watching unsignaled->signaled transitions, an already-signaled
            // fence has an unknown completion instant and must not be recorded as GPU physics cost.
            completionStatus = ObservedFenceCompletionStatus::CompletedWithoutTimestamp;
        }
        if (completionStatus == ObservedFenceCompletionStatus::InFlight && waitForCompletion) {
            SDL_WaitForGPUFences(resources.gpuDevice, true, &entry.submissionFence, 1U);
            completionNanoseconds = currentSteadyClockNanosecondsNow();
            completionStatus = ObservedFenceCompletionStatus::CompletedWithTimestamp;
        }
        if (completionStatus == ObservedFenceCompletionStatus::InFlight) {
            pendingSubmissions[writeIndex++] = entry;
            continue;
        }
        if (completionStatus == ObservedFenceCompletionStatus::CompletedWithTimestamp &&
            entry.physicsEventCount > 0U &&
            completionNanoseconds > entry.dispatchStartSteadyClockNanoseconds) {
            const double elapsedMilliseconds =
                static_cast<double>(completionNanoseconds - entry.dispatchStartSteadyClockNanoseconds) * 1.0e-6;
            recordCompletedReplayFrameDuration(persistence, entry.physicsEventCount, elapsedMilliseconds);
        }
        if (entry.submissionFence != resources.pendingPlanetReadbackFence &&
            entry.submissionFence != resources.pendingOrbitalTimeJumpFence &&
            !isFenceReferencedByProbeRing(resources, entry.submissionFence)) {
            queueRetiredSubmissionFence(resources, entry.submissionFence);
        }
    }
    pendingSubmissions.resize(writeIndex);
}

void retirePlanetReadbackFence(GpuSimulationResources& resources) noexcept {
    SDL_GPUFence* completedFence = std::exchange(resources.pendingPlanetReadbackFence, nullptr);
    resources.pendingPlanetReadback = {};
    if (completedFence != nullptr && !isSubmissionFenceReferenced(resources, completedFence)) {
        queueRetiredSubmissionFence(resources, completedFence);
    }
}

bool isSubmissionFenceReferenced(const GpuSimulationResources& resources, SDL_GPUFence* fence) noexcept {
    return fence != nullptr && (fence == resources.pendingPlanetReadbackFence ||
        fence == resources.pendingOrbitalTimeJumpFence ||
        isFenceReferencedByProbeRing(resources, fence) || isFenceReferencedByReplayTiming(resources, fence));
}

void retireOrbitalTimeJumpFence(GpuSimulationResources& resources, bool waitForCompletion) noexcept {
    SDL_GPUFence* const fence = resources.pendingOrbitalTimeJumpFence;
    if (fence == nullptr) {
        return;
    }
    const bool completed = waitForCompletion
        ? SDL_WaitForGPUFences(resources.gpuDevice, true, &fence, 1U)
        : SDL_QueryGPUFence(resources.gpuDevice, fence);
    if (completed) {
        resources.pendingOrbitalTimeJumpFence = nullptr;
        if (!isSubmissionFenceReferenced(resources, fence)) {
            enqueueOrReleaseRetiredSubmissionFence(resources, fence);
        }
    }
}

} // namespace derivean::render::simulation
