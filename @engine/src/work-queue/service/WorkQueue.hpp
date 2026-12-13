#pragma once

#include <algorithm>
#include <atomic>
#include <concepts>
#include <cstddef>
#include <exception>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

namespace derivean::engine {

// One synchronous batch at a time. The caller participates and owns the queue through return or unwinding.
// C++23 N4950 (credits.md): [atomics.order], [atomics.wait], [thread.jthread.cons], [propagation].
class WorkQueue final {
  public:
    explicit WorkQueue(std::size_t threadCount = 1) : workers_(threadCount == 0 ? 0 : threadCount - 1) {
        if (threadCount == 0) {
            throw std::invalid_argument("WorkQueue needs at least the calling thread");
        }
    }

    WorkQueue(const WorkQueue&) = delete;
    WorkQueue& operator=(const WorkQueue&) = delete;
    WorkQueue(WorkQueue&&) = delete;
    WorkQueue& operator=(WorkQueue&&) = delete;

    // Evaluate each index in [0, count) once. Calls share the callable and must write independent output slots.
    // Execution order is unspecified. Discard all outputs on failure. Started calls finish before
    // the lowest failing index's exception escapes. A nested or concurrent submission throws std::logic_error.
    template <typename Evaluation>
        requires std::same_as<std::invoke_result_t<Evaluation&, std::size_t>, void>
    void runBatch(std::size_t count, Evaluation&& evaluate) {
        const Submission submission{active_};
        if (workers_.empty() || count < 2) {
            for (std::size_t index = 0; index < count; ++index) {
                evaluate(std::size_t{index});
            }
            return;
        }

        const auto workerCount = std::min(count - 1, workers_.size());
        // Multiple claims per thread distribute clustered expensive regions. Bound each claim even in large batches.
        constexpr std::size_t targetClaimsPerThread = 4;
        constexpr std::size_t maximumClaim = 16;
        const auto claim = std::clamp<std::size_t>(count / (workerCount + 1) / targetClaimsPerThread, 1, maximumClaim);
        std::atomic<std::size_t> next{0};
        std::mutex failureMutex;
        std::atomic<std::size_t> failedIndex{count};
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
        dispatch(workerCount, consume);
        if (failure) {
            std::rethrow_exception(failure);
        }
    }

  private:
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

    // Each worker joins independently, including during unwinding if a later thread cannot be created.
    class Worker final {
      public:
        Worker() : thread_(&Worker::run, this) {
        }

        ~Worker() {
            // An idle worker has no context. Wake it to exit before the jthread joins.
            signal();
        }

        Worker(const Worker&) = delete;
        Worker& operator=(const Worker&) = delete;

        template <typename Consumer> void start(const Consumer& consume) noexcept {
            // Borrow the typed consumer only until wait(). The worker never copies a caller's captures.
            static_assert(std::is_nothrow_invocable_v<const Consumer&>);
            context_ = &consume;
            invoke_ = [](const void* context) noexcept {
                (*static_cast<const Consumer*>(context))();
            };
            signal();
        }

        void wait() noexcept {
            pending_.wait(true, std::memory_order_acquire);
        }

      private:
        void signal() noexcept {
            pending_.store(true, std::memory_order_release);
            pending_.notify_one();
        }

        void run() noexcept {
            for (;;) {
                pending_.wait(false, std::memory_order_acquire);
                if (!context_) {
                    return;
                }
                invoke_(context_);
                context_ = nullptr;
                pending_.store(false, std::memory_order_release);
                pending_.notify_one();
            }
        }

        // Only the caller sets pending, only this worker clears it. Neither can miss a whole transition.
        std::atomic<bool> pending_{false};
        const void* context_ = nullptr;
        void (*invoke_)(const void*) noexcept = nullptr;
        std::jthread thread_;
    };

    // The release/acquire handoffs publish the borrowed callback and fence every output before it leaves scope.
    void dispatch(std::size_t workerCount, const auto& consume) noexcept {
        for (std::size_t index = 0; index < workerCount; ++index) {
            workers_[index].start(consume);
        }
        consume();
        for (std::size_t index = 0; index < workerCount; ++index) {
            workers_[index].wait();
        }
    }

    std::atomic_flag active_{};
    std::vector<Worker> workers_;
};

} // namespace derivean::engine
