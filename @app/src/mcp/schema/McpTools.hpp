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
    std::function<nlohmann::json()> screenshot{};
    std::function<McpToolCallOutcome(const nlohmann::json&)> setView{};
    // A non-null return describes why the command was rejected.
    std::function<const char*(double seconds)> step;
    std::function<const char*(const nlohmann::json&)> saveCheckpoint{};
    std::function<const char*(const nlohmann::json&)> visitSurface{};
    std::function<const char*(const nlohmann::json&)> controlPlayer{};
    std::function<const char*(bool running)> setRunning;
    std::function<const char*(const nlohmann::json&)> reset;
    std::function<nlohmann::json(double minimumMeters, std::optional<engine::planetEvent::PlanetEventKind>)>
        findPlanetEvents{};
    std::function<McpToolCallOutcome(const PlanetCellLookupRequest&)> readPlanetCell{};
    std::function<McpToolCallOutcome(const PlanetCellQueryRequest&)> queryPlanetCells{};
};

} // namespace derivean::application
