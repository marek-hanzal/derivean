#include "threading/fn/PreferredNativeWorkerCount.hpp"

#include <algorithm>
#include <thread>

#if defined(__APPLE__)
#include <sys/sysctl.h>
#endif

namespace derivean::engine::threading {

std::uint32_t preferredNativeWorkerCount(ThreadQualityOfService quality) noexcept {
#if defined(__APPLE__)
    std::uint32_t performanceCores = 0;
    std::uint32_t efficiencyCores = 0;
    std::size_t performanceSize = sizeof(performanceCores);
    std::size_t efficiencySize = sizeof(efficiencyCores);
    if (sysctlbyname("hw.perflevel0.physicalcpu", &performanceCores, &performanceSize, nullptr, 0) == 0 &&
        sysctlbyname("hw.perflevel1.physicalcpu", &efficiencyCores, &efficiencySize, nullptr, 0) == 0) {
        if (quality == ThreadQualityOfService::EfficiencyCore) {
            return std::clamp(efficiencyCores, 1U, 4U);
        }
        // Keep two cores available for render/OS; the dispatching thread also computes.
        return performanceCores > 3U ? std::min(performanceCores - 3U, 7U) : 1U;
    }
#endif
    const auto hardwareThreads = std::thread::hardware_concurrency();
    return quality == ThreadQualityOfService::PerformanceCore ? std::clamp(hardwareThreads / 2U, 1U, 6U)
                                                              : (hardwareThreads > 4U ? 2U : 1U);
}

} // namespace derivean::engine::threading
