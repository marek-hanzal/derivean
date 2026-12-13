#pragma once

#include <algorithm>
#include <atomic>
#include <concepts>
#include <cstddef>
#include <exception>
#include <functional>
#include <mutex>
#include <semaphore>
#include <stdexcept>
#include <thread>
#include <vector>

namespace derivean::engine {

// One synchronous batch at a time. The caller participates and owns the queue through return or unwinding.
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
    // On failure discard the batch. All started calls finish before the lowest failing index's exception escapes.
    template <typename Evaluation>
        requires std::same_as<std::invoke_result_t<Evaluation&, std::size_t>, void>
    void runBatch(std::size_t count, Evaluation&& evaluate) {
        const Submission submission{active_};
        if (workers_.empty() || count < 2) {
            for (std::size_t index = 0; index < count; ++index) {
                evaluate(index);
            }
            return;
        }

        std::atomic<std::size_t> next{0};
        std::mutex failureMutex;
        std::size_t failedIndex = count;
        std::exception_ptr failure;
        const auto consume = [&]() noexcept {
            auto index = next.load(std::memory_order_relaxed);
            while (index < count) {
                if (!next.compare_exchange_weak(index, index + 1, std::memory_order_relaxed)) {
                    continue;
                }
                try {
                    evaluate(index);
                } catch (...) {
                    // Monotone claims guarantee that every lower index is already in flight or finished.
                    next.store(count, std::memory_order_relaxed);
                    const std::lock_guard lock{failureMutex};
                    if (index < failedIndex) {
                        failedIndex = index;
                        failure = std::current_exception();
                    }
                    return;
                }
                index = next.load(std::memory_order_relaxed);
            }
        };
        dispatch(std::min(count - 1, workers_.size()), std::cref(consume));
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
        Worker()
            : thread_([this] {
                  for (;;) {
                      ready_.acquire();
                      if (!work_) {
                          return;
                      }
                      (*work_)();
                      finished_.release();
                  }
              }) {
        }

        ~Worker() {
            work_ = nullptr;
            ready_.release();
        }

        Worker(const Worker&) = delete;
        Worker& operator=(const Worker&) = delete;

        void start(const std::function<void()>& work) noexcept {
            work_ = &work;
            ready_.release();
        }

        void wait() noexcept {
            finished_.acquire();
        }

      private:
        std::binary_semaphore ready_{0};
        std::binary_semaphore finished_{0};
        const std::function<void()>* work_ = nullptr;
        std::jthread thread_;
    };

    // The semaphore handoffs publish the borrowed callback and fence every output before it leaves scope.
    void dispatch(std::size_t workerCount, const std::function<void()>& work) noexcept {
        for (std::size_t index = 0; index < workerCount; ++index) {
            workers_[index].start(work);
        }
        work();
        for (std::size_t index = 0; index < workerCount; ++index) {
            workers_[index].wait();
        }
    }

    std::atomic_flag active_{};
    std::vector<Worker> workers_;
};

} // namespace derivean::engine
