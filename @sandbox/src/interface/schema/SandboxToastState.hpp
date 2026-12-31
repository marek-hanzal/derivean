#pragma once

#include <chrono>
#include <string>

namespace derivean::sandbox {

struct SandboxToastState {
    bool visible = false;
    bool isError = false;
    std::string message;
    std::chrono::steady_clock::time_point expiresAt{};
};

} // namespace derivean::sandbox
