#pragma once

#include <cstdint>

namespace derivean::application::tool {

struct LiveDiagnosticsStats {
    double initializationMilliseconds;
    double liveRunMilliseconds;
    double jumpRunMilliseconds;
    double executedSubstepDeltaSeconds;
    std::uint64_t totalLiveSubsteps;
    double liveCourantNumber;
};

} // namespace derivean::application::tool
