#include "frame/fn/GpuSubmissionFences.hpp"

#include "gpu/type/GpuSimulationResources.hpp"

#include <array>
#include <utility>

namespace derivean::render::simulation {

namespace {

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

void retirePlanetReadbackFence(GpuSimulationResources& resources) noexcept {
    SDL_GPUFence* completedFence = std::exchange(resources.pendingPlanetReadbackFence, nullptr);
    resources.pendingPlanetReadback = {};
    if (completedFence != nullptr && !isSubmissionFenceReferenced(resources, completedFence)) {
        queueRetiredSubmissionFence(resources, completedFence);
    }
}

bool isSubmissionFenceReferenced(const GpuSimulationResources& resources, SDL_GPUFence* fence) noexcept {
    return fence != nullptr && (fence == resources.pendingPlanetReadbackFence ||
        fence == resources.pendingOrbitalTimeJumpFence);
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
