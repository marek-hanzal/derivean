#pragma once

#include <SDL3/SDL_gpu.h>
#include <condition_variable>
#include <cstdint>
#include <mutex>
#include <thread>
#include <vector>

namespace derivean::render::simulation {

// Dedicated RAII fence completion observer that stamps GPU completion times asynchronously
// via read-only SDL_QueryGPUFence without blocking main-thread command submission or including
// post-completion CPU/VSync wait before pollCompletedReadbacks (#130).
class ReplayFenceTimingObserver {
public:
    ReplayFenceTimingObserver() = default;
    ~ReplayFenceTimingObserver();

    ReplayFenceTimingObserver(const ReplayFenceTimingObserver&) = delete;
    ReplayFenceTimingObserver& operator=(const ReplayFenceTimingObserver&) = delete;

    void configureDevice(SDL_GPUDevice* gpuDevice) noexcept;
    void stop() noexcept;

    void registerSubmissionFence(SDL_GPUFence* submissionFence) noexcept;
    bool tryConsumeCompletionNanoseconds(
        SDL_GPUFence* submissionFence,
        bool removeIfIncomplete,
        std::uint64_t& outputCompletionNanoseconds
    ) noexcept;

private:
    struct ObservedFenceTimingSlot {
        SDL_GPUFence* submissionFence = nullptr;
        std::uint64_t completionSteadyClockNanoseconds = 0ULL;
        bool isCompleted = false;
    };

    void observerLoop() noexcept;

    std::mutex mutex_{};
    std::condition_variable wakeCondition_{};
    std::thread observerThread_{};
    SDL_GPUDevice* gpuDevice_ = nullptr;
    bool stopRequested_ = false;
    std::vector<ObservedFenceTimingSlot> observedFenceSlots_{};
};

} // namespace derivean::render::simulation
