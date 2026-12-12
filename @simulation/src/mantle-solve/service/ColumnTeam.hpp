#pragma once

#include <atomic>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <thread>
#include <type_traits>
#include <vector>

namespace derivean::simulation::mantle {

// One private solve owns the team. The calling thread participates in
// every operation. Workers park between operations, including while the
// caller handles small coarse grids and ordered floating point reductions.
class ColumnTeam {
  public:
    explicit ColumnTeam(std::size_t participants) : participants_(participants), waves_(participants) {
        if (participants == 0) {
            throw std::invalid_argument("A column solve requires a participant");
        }
        try {
            for (std::size_t index = 1; index < participants; ++index) {
                workers_.emplace_back([this, index] {
                    serve(index);
                });
            }
        } catch (...) {
            stop();
            throw;
        }
    }

    ~ColumnTeam() {
        stop();
    }

    // Only the owning planet worker submits jobs. All participating
    // ranges finish before the borrowed operation leaves scope.
    template <typename Operation> void run(const Operation& operation) {
        static_assert(std::is_nothrow_invocable_v<const Operation&, std::size_t, std::size_t>);
        remaining_.store(workers_.size(), std::memory_order_relaxed);
        operation_ = std::cref(operation);
        generation_.fetch_add(1, std::memory_order_release);
        generation_.notify_all();
        operation_(0, participants_);
        // Each decrement acquires the previous completion. Observing
        // zero joins all range writes before releasing the callback.
        while (auto remaining = remaining_.load(std::memory_order_acquire)) {
            remaining_.wait(remaining, std::memory_order_relaxed);
        }
        operation_ = {};
    }

    // Only a few columns separate successive wavefronts. Publish to
    // separate cache lines, then acquire every predecessor before reading
    // neighbouring values. No thread waits here outside an active sweep.
    void finishWave(std::size_t worker) noexcept {
        constexpr unsigned spinAttempts = 4096;
        auto& current = waves_[worker].completed;
        const auto wave = current.load(std::memory_order_relaxed) + 1;
        current.store(wave, std::memory_order_release);
        for (auto& other : waves_) {
            unsigned attempts = 0;
            while (other.completed.load(std::memory_order_acquire) < wave) {
                if (++attempts >= spinAttempts) {
                    std::this_thread::yield();
                }
            }
        }
    }

  private:
    void stop() {
        stopping_ = true;
        generation_.fetch_add(1, std::memory_order_release);
        generation_.notify_all();
        workers_.clear();
    }

    void serve(std::size_t index) {
        std::size_t previous = 0;
        for (;;) {
            while (generation_.load(std::memory_order_acquire) == previous) {
                generation_.wait(previous, std::memory_order_relaxed);
            }
            if (stopping_) {
                return;
            }
            ++previous;
            operation_(index, participants_);
            if (remaining_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                remaining_.notify_one();
            }
        }
    }

    struct alignas(128) Wave {
        std::atomic<std::size_t> completed{0};
    };

    std::atomic<std::size_t> remaining_{0};
    const std::size_t participants_;
    std::vector<Wave> waves_;
    std::atomic<std::size_t> generation_{0};
    std::function<void(std::size_t, std::size_t)> operation_;
    bool stopping_ = false;
    std::vector<std::jthread> workers_;
};

} // namespace derivean::simulation::mantle
