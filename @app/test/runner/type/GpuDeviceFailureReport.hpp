#pragma once

#include <string>

namespace derivean::application::test {

struct GpuDeviceFailureReport {
    bool confirmed = false;
    std::string targetName;
    std::string failurePhase;
    std::string originalError;
};

} // namespace derivean::application::test
