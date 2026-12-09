#pragma once

#include "free-surface-lab/schema/FreeSurfaceLabProfile.hpp"
#include "planet-event/schema/PlanetEventKind.hpp"

#include <nlohmann/json.hpp>
#include <optional>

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
    std::function<bool(FreeSurfaceLabProfile)> setLabProfile{};
    std::function<nlohmann::json(double minimumMeters, std::optional<engine::planetEvent::PlanetEventKind>)> findPlanetEvents{};
    std::function<bool(bool raised)> resetMeltTransfer{};
    std::function<bool(double seconds)> advanceMeltTransfer{};
    std::function<bool(double preparedFirstCellMassFraction)> resetCoveredMelt{};
    std::function<bool(double seconds)> advanceCoveredMelt{};
    std::function<const char*()> applyCoveredMelt{};
};

} // namespace derivean::application
