#pragma once

namespace derivean::simulation {

struct CoolingStepCursor {
    double ageSeconds = 0.0;
    double nextStepLimitSeconds = 0.0;
    double latestRequestedSeconds = 0.0;
};

} // namespace derivean::simulation
