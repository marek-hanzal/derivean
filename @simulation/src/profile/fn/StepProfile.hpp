#pragma once

#include "profile/type/StepProfile.hpp"

#include <atomic>
#include <chrono>
#include <cstdint>

namespace derivean::profile {

StepProfile* activeProfile();
void setActiveProfile(StepProfile* profile);

// Binds StepProfile instrumentation strictly to the current execution thread and RAII scope so
// concurrent world evolutions on other threads never leak step counts or timings.
class ScopedStepProfile {
public:
    explicit ScopedStepProfile(StepProfile* profile) : previous_(activeProfile()) {
        setActiveProfile(profile);
    }
    ~ScopedStepProfile() { setActiveProfile(previous_); }
    ScopedStepProfile(const ScopedStepProfile&) = delete;
    ScopedStepProfile& operator=(const ScopedStepProfile&) = delete;

private:
    StepProfile* previous_{nullptr};
};

class ScopedTimer {
public:
    explicit ScopedTimer(std::atomic<uint64_t>* field) : target_(field) {
        if (target_) start_ = std::chrono::steady_clock::now();
    }

    ~ScopedTimer() {
        if (target_) {
            const auto elapsed = std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - start_).count();
            target_->fetch_add(uint64_t(elapsed > 0 ? elapsed : 0), std::memory_order_relaxed);
        }
    }

    ScopedTimer(const ScopedTimer&) = delete;
    ScopedTimer& operator=(const ScopedTimer&) = delete;

private:
    std::atomic<uint64_t>* target_{};
    std::chrono::steady_clock::time_point start_{};
};

} // namespace derivean::profile
