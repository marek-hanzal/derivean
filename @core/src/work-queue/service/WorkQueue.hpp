// Cohesive synchronous spin-caught WorkQueue (~260 lines): owns worker lifecycle, optional worker QoS
// configuration, lock-free epoch dispatch, and deterministic lowest-index exception propagation.
#pragma once

#include "threading/fn/ApplyThreadQualityOfService.hpp"

#include <algorithm>
#include <atomic>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <mutex>
#include <optional>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

namespace derivean::core {

// One synchronous batch at a time. The caller participates and owns the queue through return or unwinding.
// C++23 N4950 (credits.md): [atomics.order], [atomics.wait], [thread.jthread.cons], [propagation].
class WorkQueue final {
  public:
    explicit WorkQueue(std::size_t threadCount = 1,
                       std::optional<threading::ThreadQualityOfService> workerQualityOfService = std::nullopt)
        : workerQualityOfService_(workerQualityOfService) {
        if (threadCount == 0) {
            throw std::invalid_argument("WorkQueue needs at least the calling thread");
        }
        const std::size_t workerCount = threadCount - 1U;
        workers_.reserve(workerCount);
        try {
            for (std::size_t index = 0; index < workerCount; ++index) {
                workers_.emplace_back(&WorkQueue::runWorker, this);
            }
        } catch (...) {
            shutdownWorkers();
            throw;
        }
    }

    ~WorkQueue() {
        shutdownWorkers();
    }

    WorkQueue(const WorkQueue&) = delete;
    WorkQueue& operator=(const WorkQueue&) = delete;
    WorkQueue(WorkQueue&&) = delete;
    WorkQueue& operator=(WorkQueue&&) = delete;

    [[nodiscard]] std::size_t threadCount() const noexcept {
        return workers_.size() + 1U;
    }

    // Evaluate each index in [0, count) once. Calls share the callable and must write independent output slots.
    // Execution order is unspecified. Discard all outputs on failure. Started calls finish before
    // the lowest failing index's exception escapes. A nested or concurrent submission throws std::logic_error.
    template <typename Evaluation>
        requires std::same_as<std::invoke_result_t<Evaluation&, std::size_t>, void>
    void runBatch(std::size_t count, Evaluation&& evaluate) {
        const Submission submission{active_};
        if (workers_.empty() || count < 2U) {
            for (std::size_t index = 0; index < count; ++index) {
                evaluate(std::size_t{index});
            }
            return;
        }

        const auto participatingWorkers = std::min(count - 1U, workers_.size());
        // Multiple claims per thread distribute clustered expensive regions. Bound each claim even in large batches.
        constexpr std::size_t targetClaimsPerThread = 4U;
        constexpr std::size_t maximumClaim = 16U;
        const auto claim =
            std::clamp<std::size_t>(count / (participatingWorkers + 1U) / targetClaimsPerThread, 1U, maximumClaim);
        alignas(cacheLineBytes) std::atomic<std::size_t> next{0U};
        alignas(cacheLineBytes) std::atomic<std::size_t> failedIndex{count};
        std::mutex failureMutex;
        std::exception_ptr failure;
        const auto consume = [&]() noexcept {
            auto index = next.load(std::memory_order_relaxed);
            while (index < count) {
                const auto end = index + std::min(count - index, claim);
                if (!next.compare_exchange_weak(index, end, std::memory_order_relaxed)) {
                    continue;
                }
                try {
                    for (; index < end; ++index) {
                        if (index >= failedIndex.load(std::memory_order_relaxed)) {
                            return;
                        }
                        evaluate(std::size_t{index});
                    }
                } catch (...) {
                    // Stop new claims. Earlier claims still run up to the lowest failure, even when a
                    // later block failed first. Completion order cannot choose the propagated exception.
                    next.store(count, std::memory_order_relaxed);
                    const std::lock_guard lock{failureMutex};
                    if (index < failedIndex.load(std::memory_order_relaxed)) {
                        failedIndex.store(index, std::memory_order_relaxed);
                        failure = std::current_exception();
                    }
                    return;
                }
                index = next.load(std::memory_order_relaxed);
            }
        };
        dispatch(consume);
        if (failure) {
            std::rethrow_exception(failure);
        }
    }

  private:
    // 128-byte isolation covers both 64-byte x86-64 and 128-byte Apple Silicon cache lines portably.
    static constexpr std::size_t cacheLineBytes = 128U;
    static constexpr std::uint32_t workerSpinIterations = 2048U;
    static constexpr std::uint32_t workerYieldIterations = 8U;
    static constexpr std::uint32_t coordinatorSpinIterations = 2048U;
    static constexpr std::uint32_t coordinatorYieldIterations = 8U;

    class Submission final {
      public:
        explicit Submission(std::atomic_flag& active) : active_(active) {
            if (active_.test_and_set(std::memory_order_acquire)) {
                throw std::logic_error("WorkQueue already has an active batch");
            }
        }

        ~Submission() {
            active_.clear(std::memory_order_release);
        }

        Submission(const Submission&) = delete;
        Submission& operator=(const Submission&) = delete;

      private:
        std::atomic_flag& active_;
    };

    void shutdownWorkers() noexcept {
        if (workers_.empty()) {
            return;
        }
        stopping_ = true;
        const std::uint64_t nextEpoch = epoch_.load(std::memory_order_relaxed) + 1U;
        epoch_.store(nextEpoch, std::memory_order_seq_cst);
        if (sleepingWorkers_.load(std::memory_order_seq_cst) > 0U) {
            epoch_.notify_all();
        }
        workers_.clear();
    }

    [[nodiscard]] std::uint64_t waitForEpoch(std::uint64_t observedEpoch) noexcept {
        for (std::uint32_t spin = 0U; spin < workerSpinIterations; ++spin) {
            const std::uint64_t currentEpoch = epoch_.load(std::memory_order_acquire);
            if (currentEpoch != observedEpoch) {
                return currentEpoch;
            }
            std::atomic_signal_fence(std::memory_order_seq_cst);
        }
        for (std::uint32_t yieldSpin = 0U; yieldSpin < workerYieldIterations; ++yieldSpin) {
            std::this_thread::yield();
            const std::uint64_t currentEpoch = epoch_.load(std::memory_order_acquire);
            if (currentEpoch != observedEpoch) {
                return currentEpoch;
            }
        }
        sleepingWorkers_.fetch_add(1U, std::memory_order_seq_cst);
        std::uint64_t currentEpoch = epoch_.load(std::memory_order_seq_cst);
        while (currentEpoch == observedEpoch) {
            epoch_.wait(observedEpoch, std::memory_order_acquire);
            currentEpoch = epoch_.load(std::memory_order_acquire);
        }
        sleepingWorkers_.fetch_sub(1U, std::memory_order_acq_rel);
        return currentEpoch;
    }

    void waitForWorkers() noexcept {
        for (std::uint32_t spin = 0U; spin < coordinatorSpinIterations; ++spin) {
            if (remainingWorkers_.load(std::memory_order_acquire) < 2U) {
                return;
            }
            std::atomic_signal_fence(std::memory_order_seq_cst);
        }
        for (std::uint32_t yieldSpin = 0U; yieldSpin < coordinatorYieldIterations; ++yieldSpin) {
            std::this_thread::yield();
            if (remainingWorkers_.load(std::memory_order_acquire) < 2U) {
                return;
            }
        }
        std::size_t state = remainingWorkers_.load(std::memory_order_acquire);
        while (state >= 2U) {
            if ((state & 1U) == 0U) {
                if (!remainingWorkers_.compare_exchange_weak(state, state | 1U, std::memory_order_acq_rel,
                                                             std::memory_order_acquire)) {
                    continue;
                }
                state |= 1U;
            }
            remainingWorkers_.wait(state, std::memory_order_acquire);
            state = remainingWorkers_.load(std::memory_order_acquire);
        }
    }

    void runWorker() noexcept {
        if (workerQualityOfService_.has_value()) {
            threading::applyCurrentThreadQualityOfService(*workerQualityOfService_);
        }
        std::uint64_t observedEpoch = 0U;
        for (;;) {
            observedEpoch = waitForEpoch(observedEpoch);
            if (stopping_) {
                return;
            }
            invoke_(context_);
            // Bit 0 records whether the coordinator entered waitForWorkers(); only the last finisher notifies it.
            if (remainingWorkers_.fetch_sub(2U, std::memory_order_acq_rel) == 3U) {
                remainingWorkers_.notify_one();
            }
        }
    }

    // The release/acquire handoffs publish the borrowed callback and fence every output before it leaves scope.
    template <typename Consumer> void dispatch(const Consumer& consume) noexcept {
        static_assert(std::is_nothrow_invocable_v<const Consumer&>);
        context_ = &consume;
        invoke_ = [](const void* context) noexcept {
            (*static_cast<const Consumer*>(context))();
        };
        remainingWorkers_.store(workers_.size() * 2U, std::memory_order_relaxed);
        const std::uint64_t nextEpoch = epoch_.load(std::memory_order_relaxed) + 1U;
        epoch_.store(nextEpoch, std::memory_order_seq_cst);
        if (sleepingWorkers_.load(std::memory_order_seq_cst) > 0U) {
            epoch_.notify_all();
        }
        consume();
        waitForWorkers();
        context_ = nullptr;
        invoke_ = nullptr;
    }

    alignas(cacheLineBytes) std::atomic_flag active_{};
    std::optional<threading::ThreadQualityOfService> workerQualityOfService_;
    std::vector<std::jthread> workers_;

    // Coordinator writes these once per batch; workers only read them after acquiring epoch_.
    alignas(cacheLineBytes) const void* context_ = nullptr;
    void (*invoke_)(const void*) noexcept = nullptr;
    bool stopping_ = false;
    std::atomic<std::uint64_t> epoch_{0U};

    // High bits hold active worker count; bit 0 marks that the coordinator is waiting.
    alignas(cacheLineBytes) std::atomic<std::size_t> remainingWorkers_{0U};

    // Untouched during hot spin-caught loops; updated only when workers enter or leave atomic::wait().
    alignas(cacheLineBytes) std::atomic<std::size_t> sleepingWorkers_{0U};
};

} // namespace derivean::core
