#pragma once

#include <string>

namespace derivean::application::test {

struct GpuDeviceHealthStatus {
    bool healthy = true;
    std::string failurePhase;
    std::string errorMessage;
};

} // namespace derivean::application::test
