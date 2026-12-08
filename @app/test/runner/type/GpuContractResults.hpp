#pragma once

#include "runner/type/GpuDeviceFailureReport.hpp"

#include <utility>
#include <vector>

namespace derivean::application::test {

struct GpuContractResults {
    bool passed = true;
    bool abortedByDeviceFailure = false;
    GpuDeviceFailureReport deviceFailure;
    std::vector<std::pair<const char*, bool>> summaryResults;
};

} // namespace derivean::application::test
