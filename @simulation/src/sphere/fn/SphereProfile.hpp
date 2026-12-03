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
    std::atomic<uint64_t> condensationUs{};
    std::atomic<uint64_t> rheologyUs{};
    std::atomic<uint64_t> lidAssembleUs{};
    std::atomic<uint64_t> lidSolveUs{};
    std::atomic<uint64_t> lidStrainUs{};
    std::atomic<uint64_t> lidForceErrUs{};
    std::atomic<uint64_t> lidContactUs{};
    std::atomic<uint64_t> lidCgIters{};
    std::atomic<uint64_t> lidSolves{};
    std::atomic<uint64_t> mgRebuilds{};
    std::atomic<uint64_t> picardPasses{};
    std::atomic<uint64_t> subductionUs{};
    std::atomic<uint64_t> subPrepUs{};
    std::atomic<uint64_t> subPhase1Us{};
    std::atomic<uint64_t> subPhase2Us{};
    std::atomic<uint64_t> subFinishUs{};
    std::atomic<uint64_t> crustTransportUs{};
    std::atomic<uint64_t> ctPackUs{};
    std::atomic<uint64_t> ctShipUs{};
    std::atomic<uint64_t> ctGatherUs{};
    std::atomic<uint64_t> crustSubsteps{};
    std::atomic<uint64_t> crustExchangeUs{};
    std::atomic<uint64_t> elevationUs{};
    std::atomic<uint64_t> flexCgIters{};
    std::atomic<uint64_t> seaLevelUs{};
    std::atomic<uint64_t> basinSortUs{};
    std::atomic<uint64_t> basinCatchUs{};
    std::atomic<uint64_t> basinSpillUs{};
    std::atomic<uint64_t> basinWriteUs{};
    std::atomic<uint64_t> seaLevelCalls{};
    std::atomic<uint64_t> publishMarineUs{};
    std::atomic<uint64_t> publishSurfaceUs{};
    std::atomic<uint64_t> climateUs{};
    std::atomic<uint64_t> dynamicUpwindSteps{};
    std::atomic<uint64_t> riversUs{};
    std::atomic<uint64_t> coastsUs{};
    std::atomic<uint64_t> windUs{};
    std::atomic<uint64_t> crustWaterUs{};
    std::atomic<uint64_t> carbonUs{};
    std::atomic<uint64_t> impactsUs{};
    std::atomic<uint64_t> landformUs{};
    std::atomic<uint64_t> landformAdvectUs{};
    std::atomic<uint64_t> landformRouteUs{};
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
