#pragma once

#include <nlohmann/json.hpp>

#include <functional>

namespace derivean::application {

struct McpTools {
    double minimumStepSeconds;
    double maximumStepSeconds;
    const char* readingsDescription;
    std::function<nlohmann::json()> readState;
    // A non-null return describes why the command was rejected.
    std::function<const char*(double seconds)> step;
    std::function<const char*(bool running)> setRunning;
    std::function<void()> reset;
    std::function<void(bool flat)> setLabProfile{};
};

} // namespace derivean::application
