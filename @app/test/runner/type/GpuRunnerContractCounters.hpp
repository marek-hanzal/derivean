#pragma once

#include "runner/type/GpuDeviceFailureReport.hpp"

#include <vector>

namespace derivean::application::test {

struct GpuRunnerContractCounters {
    int acquireCalls = 0;
    int submitCalls = 0;
    int waitCalls = 0;
    int releaseFenceCalls = 0;
    int healthCheckCalls = 0;
    int firstSuiteCalls = 0;
    int secondSuiteCalls = 0;
    int thirdSuiteCalls = 0;
    std::vector<int> executionOrder;
    std::vector<GpuDeviceFailureReport> reportedFailures;
};

} // namespace derivean::application::test
