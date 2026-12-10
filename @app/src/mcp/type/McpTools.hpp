#pragma once

#include "mcp/schema/McpToolCallOutcome.hpp"
#include "planet-cell-mcp/schema/PlanetCellLookupRequest.hpp"
#include "planet-cell-mcp/schema/PlanetCellQueryRequest.hpp"
#include "planet-event/schema/PlanetEventKind.hpp"

#include <nlohmann/json.hpp>

#include <functional>
#include <optional>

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
    std::function<nlohmann::json(double minimumMeters, std::optional<engine::planetEvent::PlanetEventKind>)>
        findPlanetEvents{};
    std::function<const char*(double massFraction, double releaseFraction)> applyCoveredMelt{};
    std::function<McpToolCallOutcome(const PlanetCellLookupRequest&)> readPlanetCell{};
    std::function<McpToolCallOutcome(const PlanetCellQueryRequest&)> queryPlanetCells{};
};

} // namespace derivean::application
