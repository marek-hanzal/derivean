#pragma once

#include "runner/type/GpuContractResults.hpp"
#include "runner/type/GpuDeviceFailureReport.hpp"

namespace derivean::application::test {

struct GpuSmokeRunResult {
    bool passed = false;
    bool abortedByDeviceFailure = false;
    GpuDeviceFailureReport deviceFailure;
    GpuContractResults contractResults;
};

} // namespace derivean::application::test
