#pragma once

#include "runner/type/GpuDeviceFailureReport.hpp"

namespace derivean::application::test {

struct GpuSmokeBenchmarkResult {
    bool passed = false;
    GpuDeviceFailureReport deviceFailure;
};

} // namespace derivean::application::test
