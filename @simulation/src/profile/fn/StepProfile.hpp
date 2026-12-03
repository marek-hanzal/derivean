#pragma once

#include "profile/type/StepProfile.hpp"

#include <atomic>
#include <chrono>
#include <cstdint>

namespace derivean::profile {

StepProfile* activeProfile();
void setActiveProfile(StepProfile* profile);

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
