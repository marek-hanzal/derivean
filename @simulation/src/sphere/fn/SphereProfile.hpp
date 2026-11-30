#pragma once

#include <atomic>
#include <chrono>
#include <cstdint>

namespace derivean::sim {

struct SphereProfile {
    std::atomic<uint64_t> steps{};
    std::atomic<uint64_t> mantleUs{};
    std::atomic<uint64_t> heatPipesUs{};
    std::atomic<uint64_t> planetHeatUs{};
    std::atomic<uint64_t> rheologyUs{};
    std::atomic<uint64_t> lidSolveUs{};
    std::atomic<uint64_t> lidCgIters{};
    std::atomic<uint64_t> lidSolves{};
    std::atomic<uint64_t> subductionUs{};
    std::atomic<uint64_t> crustTransportUs{};
    std::atomic<uint64_t> crustSubsteps{};
    std::atomic<uint64_t> crustExchangeUs{};
    std::atomic<uint64_t> elevationUs{};
    std::atomic<uint64_t> seaLevelUs{};
    std::atomic<uint64_t> seaLevelCalls{};
    std::atomic<uint64_t> climateUs{};
    std::atomic<uint64_t> riversUs{};
    std::atomic<uint64_t> coastsUs{};
    std::atomic<uint64_t> crustWaterUs{};
    std::atomic<uint64_t> carbonUs{};
    std::atomic<uint64_t> impactsUs{};
    std::atomic<uint64_t> landformUs{};
};

inline std::atomic<SphereProfile*>& sphereProfileSlot() {
    static std::atomic<SphereProfile*> slot{nullptr};
    return slot;
}

inline SphereProfile* activeSphereProfile() {
    return sphereProfileSlot().load(std::memory_order_relaxed);
}

inline void setActiveSphereProfile(SphereProfile* profile) {
    sphereProfileSlot().store(profile, std::memory_order_relaxed);
}

struct ScopedSphereTimer {
    std::atomic<uint64_t>* target{};
    std::chrono::steady_clock::time_point start{};

    explicit ScopedSphereTimer(std::atomic<uint64_t>* field) : target(field) {
        if (target) start = std::chrono::steady_clock::now();
    }

    ~ScopedSphereTimer() {
        if (target) {
            const auto elapsed = std::chrono::duration_cast<std::chrono::microseconds>(
                std::chrono::steady_clock::now() - start).count();
            target->fetch_add(uint64_t(elapsed > 0 ? elapsed : 0), std::memory_order_relaxed);
        }
    }
};

} // namespace derivean::sim
