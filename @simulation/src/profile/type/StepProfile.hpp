#pragma once

#include <atomic>
#include <cstdint>

namespace derivean::profile {

struct StepProfile {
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

} // namespace derivean::profile
