#include "simulation/service/ReplayFenceTimingObserver.hpp"

#include <SDL3/SDL_thread.h>
#include <SDL3/SDL_timer.h>
#include <chrono>

namespace derivean::render::simulation {

namespace {

constexpr std::uint64_t kObserverPollIntervalNanoseconds = 250'000ULL;

std::uint64_t currentObserverSteadyClockNanoseconds() noexcept {
    return static_cast<std::uint64_t>(
        std::chrono::duration_cast<std::chrono::nanoseconds>(
            std::chrono::steady_clock::now().time_since_epoch()
        ).count()
    );
}

} // namespace

ReplayFenceTimingObserver::~ReplayFenceTimingObserver() {
    stop();
}

void ReplayFenceTimingObserver::configureDevice(SDL_GPUDevice* gpuDevice) noexcept {
    stop();
    std::lock_guard<std::mutex> lock(mutex_);
    gpuDevice_ = gpuDevice;
    stopRequested_ = false;
}

void ReplayFenceTimingObserver::stop() noexcept {
    {
        std::lock_guard<std::mutex> lock(mutex_);
        stopRequested_ = true;
        observedFenceSlots_.clear();
    }
    wakeCondition_.notify_all();
    if (observerThread_.joinable()) {
        observerThread_.join();
    }
    std::lock_guard<std::mutex> lock(mutex_);
    gpuDevice_ = nullptr;
    stopRequested_ = false;
}

void ReplayFenceTimingObserver::registerSubmissionFence(SDL_GPUFence* submissionFence) noexcept {
    if (submissionFence == nullptr) {
        return;
    }
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (gpuDevice_ == nullptr || stopRequested_) {
            return;
        }
        bool alreadyRegistered = false;
        for (const ObservedFenceTimingSlot& slot : observedFenceSlots_) {
            if (slot.submissionFence == submissionFence) {
                alreadyRegistered = true;
                break;
            }
        }
        if (!alreadyRegistered) {
            observedFenceSlots_.push_back(ObservedFenceTimingSlot{submissionFence, 0ULL, false});
        }
        if (!observerThread_.joinable()) {
            try {
                observerThread_ = std::thread([this]() noexcept { observerLoop(); });
            } catch (...) {
                // Fall back to main-thread SDL_QueryGPUFence in tryConsumeCompletionNanoseconds.
            }
        }
    }
    wakeCondition_.notify_one();
}

bool ReplayFenceTimingObserver::tryConsumeCompletionNanoseconds(
    SDL_GPUFence* submissionFence,
    bool removeIfIncomplete,
    std::uint64_t& outputCompletionNanoseconds
) noexcept {
    outputCompletionNanoseconds = 0ULL;
    if (submissionFence == nullptr) {
        return false;
    }
    std::lock_guard<std::mutex> lock(mutex_);
    for (std::size_t slotIndex = 0U; slotIndex < observedFenceSlots_.size(); ++slotIndex) {
        ObservedFenceTimingSlot& slot = observedFenceSlots_[slotIndex];
        if (slot.submissionFence != submissionFence) {
            continue;
        }
        if (slot.isCompleted) {
            outputCompletionNanoseconds = slot.completionSteadyClockNanoseconds;
            observedFenceSlots_.erase(
                observedFenceSlots_.begin() + static_cast<std::ptrdiff_t>(slotIndex)
            );
            return true;
        }
        if (gpuDevice_ != nullptr && SDL_QueryGPUFence(gpuDevice_, submissionFence)) {
            outputCompletionNanoseconds = currentObserverSteadyClockNanoseconds();
            observedFenceSlots_.erase(
                observedFenceSlots_.begin() + static_cast<std::ptrdiff_t>(slotIndex)
            );
            return true;
        }
        if (removeIfIncomplete) {
            observedFenceSlots_.erase(
                observedFenceSlots_.begin() + static_cast<std::ptrdiff_t>(slotIndex)
            );
        }
        return false;
    }
    if (gpuDevice_ != nullptr && SDL_QueryGPUFence(gpuDevice_, submissionFence)) {
        outputCompletionNanoseconds = currentObserverSteadyClockNanoseconds();
        return true;
    }
    return false;
}

void ReplayFenceTimingObserver::observerLoop() noexcept {
    while (true) {
        bool hasUncompletedFence = false;
        {
            std::unique_lock<std::mutex> lock(mutex_);
            wakeCondition_.wait(lock, [this]() noexcept {
                if (stopRequested_) {
                    return true;
                }
                for (const ObservedFenceTimingSlot& slot : observedFenceSlots_) {
                    if (!slot.isCompleted) {
                        return true;
                    }
                }
                return false;
            });
            if (stopRequested_) {
                break;
            }
            for (ObservedFenceTimingSlot& slot : observedFenceSlots_) {
                if (slot.isCompleted || slot.submissionFence == nullptr || gpuDevice_ == nullptr) {
                    continue;
                }
                // SDL_QueryGPUFence is a read-only, lock-free status query across Metal, D3D12, and Vulkan
                // in SDL3 3.4.20; holding mutex_ guarantees the main thread cannot detach and release the
                // fence while this query executes.
                if (SDL_QueryGPUFence(gpuDevice_, slot.submissionFence)) {
                    slot.completionSteadyClockNanoseconds = currentObserverSteadyClockNanoseconds();
                    slot.isCompleted = true;
                } else {
                    hasUncompletedFence = true;
                }
            }
        }
        if (hasUncompletedFence) {
            SDL_DelayNS(kObserverPollIntervalNanoseconds);
        }
    }
    // Release SDL thread-local state (including the Windows high-resolution waitable timer HANDLE
    // allocated lazily by SDL_DelayNS) before exiting a non-SDL std::thread.
    SDL_CleanupTLS();
}

} // namespace derivean::render::simulation
