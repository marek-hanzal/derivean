#include "mcp/fn/InvokeMcpTool.hpp"
#include "mcp/fn/ParseNonNegativeIntegerArgument.hpp"
#include "world-archive/schema/BlockReadError.hpp"

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/fn/PlanetCellQueryFieldOperations.hpp"
#include "planet-event-mcp/constant/PlanetEventMcpLimits.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "world-volume/fn/Volume.hpp"

#include <charconv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <utility>

namespace derivean::application {
namespace {

using nlohmann::json;

json buildToolReply(json structuredContent) {
    return {
        {"content", json::array({{{"type", "text"}, {"text", structuredContent.dump()}}})},
        {"structuredContent", std::move(structuredContent)},
    };
}

json buildToolError(const std::string& message) {
    return {{"content", json::array({{{"type", "text"}, {"text", message}}})}, {"isError", true}};
}

json buildToolOutcomeReply(McpToolCallOutcome outcome) {
    if (outcome.errorMessage) {
        return buildToolError(*outcome.errorMessage);
    }
    return buildToolReply(std::move(outcome.structuredContent));
}

json invokeFindPlanetEvents(const json& arguments, const McpTools& tools) {
    double minimumMeters = defaultEventMinimumDisplacementMeters;
    std::optional<engine::planetEvent::PlanetEventKind> kind;
    for (const auto& [key, value] : arguments.items()) {
        if (key == "minimumDisplacementMeters" && value.is_number()) {
            minimumMeters = value.get<double>();
            if (!std::isfinite(minimumMeters) || minimumMeters < 0.0) {
                return buildToolError("minimumDisplacementMeters must be finite and nonnegative.");
            }
        } else if (key == "kind" && value.is_string()) {
            kind = engine::planetEvent::parsePlanetEventKind(value.get_ref<const std::string&>());
            if (!kind) {
                return buildToolError("kind must be crust_fracture or terrain_movement.");
            }
        } else {
            return buildToolError(
                "Supported arguments are numeric minimumDisplacementMeters and optional string kind.");
        }
    }
    return buildToolReply(tools.findPlanetEvents(minimumMeters, kind));
}

json invokeReadPlanetCell(const json& arguments, const McpTools& tools) {
    PlanetCellLookupRequest lookup{};
    for (const auto& [key, value] : arguments.items()) {
        if (key == "cellIndex") {
            std::uint64_t parsedIndex = 0U;
            if (!parseNonNegativeIntegerArgument(value, std::numeric_limits<std::uint32_t>::max(), parsedIndex)) {
                return buildToolError("cellIndex must be a non-negative 32-bit integer.");
            }
            lookup.cellIndex = static_cast<std::uint32_t>(parsedIndex);
        } else if (key == "historyPortionIdentifier" && value.is_string()) {
            const auto& text = value.get_ref<const std::string&>();
            std::uint64_t identifier{};
            const auto result = std::from_chars(text.data(), text.data() + text.size(), identifier);
            if (result.ec != std::errc{} || result.ptr != text.data() + text.size() || !identifier) {
                return buildToolError("Expected a positive portion identifier as a decimal string.");
            }
            lookup.historyPortionIdentifier = identifier;
        } else if (key == "depthMeters" && value.is_number()) {
            lookup.depthMeters = value.get<double>();
        } else if (key == "voxelEdgeMeters" && value.is_number()) {
            lookup.voxel.edgeMeters = value.get<double>();
        } else if (key == "voxelYawDegrees" && value.is_number()) {
            lookup.voxel.yawDegrees = value.get<double>();
        } else if (key == "voxelPitchDegrees" && value.is_number()) {
            lookup.voxel.pitchDegrees = value.get<double>();
        } else if (key == "voxelRollDegrees" && value.is_number()) {
            lookup.voxel.rollDegrees = value.get<double>();
        } else if (key == "horizontalRefinements" || key == "depthRefinements") {
            std::uint64_t count{};
            if (!parseNonNegativeIntegerArgument(value, world::maximumRefinements, count)) {
                return buildToolError("Refinements must be integers within the range in tools/list.");
            }
            auto& target = key == "horizontalRefinements" ? lookup.horizontalRefinements : lookup.depthRefinements;
            target = static_cast<unsigned>(count);
        } else if (key == "latitudeDegrees" && value.is_number()) {
            const double latitudeDegrees = value.get<double>();
            if (!std::isfinite(latitudeDegrees) || latitudeDegrees < -90.0 || latitudeDegrees > 90.0) {
                return buildToolError("latitudeDegrees must be finite and within [-90, 90].");
            }
            lookup.latitudeDegrees = latitudeDegrees;
        } else if (key == "longitudeDegrees" && value.is_number()) {
            const double longitudeDegrees = value.get<double>();
            if (!std::isfinite(longitudeDegrees) || longitudeDegrees < -180.0 || longitudeDegrees > 180.0) {
                return buildToolError("longitudeDegrees must be finite and within [-180, 180].");
            }
            lookup.longitudeDegrees = longitudeDegrees;
        } else {
            return buildToolError("Unknown cell argument or invalid numeric value.");
        }
    }
    const bool hasCellIndex = lookup.cellIndex.has_value();
    const bool hasLatitude = lookup.latitudeDegrees.has_value();
    const bool hasLongitude = lookup.longitudeDegrees.has_value();
    if (hasCellIndex == (hasLatitude || hasLongitude) || hasLatitude != hasLongitude) {
        return buildToolError("Provide either cellIndex or both latitudeDegrees and longitudeDegrees.");
    }
    return buildToolOutcomeReply(tools.readPlanetCell(lookup));
}

json invokeQueryPlanetCells(const json& arguments, const McpTools& tools) {
    PlanetCellQueryRequest request{};
    bool hasField = false;
    for (const auto& [key, value] : arguments.items()) {
        if (key == "field" && value.is_string()) {
            const auto parsedField = parsePlanetCellQueryField(value.get_ref<const std::string&>());
            if (!parsedField) {
                return buildToolError("field must be one of the cell fields advertised by tools/list.");
            }
            request.field = *parsedField;
            hasField = true;
        } else if (key == "order" && value.is_string()) {
            const auto parsedOrder = parsePlanetCellQueryOrder(value.get_ref<const std::string&>());
            if (!parsedOrder) {
                return buildToolError("order must be descending or ascending.");
            }
            request.order = *parsedOrder;
        } else if (key == "limit") {
            std::uint64_t parsedLimit = 0U;
            if (!parseNonNegativeIntegerArgument(value, maximumPlanetCellQueryLimit, parsedLimit)) {
                return buildToolError("limit must be an integer between 0 and " +
                                      std::to_string(maximumPlanetCellQueryLimit) + ".");
            }
            request.limit = static_cast<std::size_t>(parsedLimit);
        } else if (key == "minimumValue" && value.is_number()) {
            const double minimumValue = value.get<double>();
            if (!std::isfinite(minimumValue)) {
                return buildToolError("minimumValue must be finite.");
            }
            request.minimumValue = minimumValue;
        } else if (key == "maximumValue" && value.is_number()) {
            const double maximumValue = value.get<double>();
            if (!std::isfinite(maximumValue)) {
                return buildToolError("maximumValue must be finite.");
            }
            request.maximumValue = maximumValue;
        } else {
            return buildToolError(
                "Supported arguments are field and optional order, limit, minimumValue, maximumValue.");
        }
    }
    if (!hasField) {
        return buildToolError("field is required.");
    }
    if (request.minimumValue && request.maximumValue && *request.minimumValue > *request.maximumValue) {
        return buildToolError("minimumValue must not exceed maximumValue.");
    }
    return buildToolOutcomeReply(tools.queryPlanetCells(request));
}

} // namespace

nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools) try {
    const auto& name = parameters.at("name");
    const auto arguments = parameters.value("arguments", json::object());

    if (name == "game_set_view" && tools.setView) {
        return buildToolOutcomeReply(tools.setView(arguments));
    }
    if (name == "game_screenshot" && tools.screenshot) {
        if (!arguments.empty()) {
            return buildToolError("This tool takes no arguments.");
        }
        auto result = tools.screenshot();
        if (result.is_null()) {
            return buildToolError("No complete image available. Check the renderer or wait for the first frame.");
        }
        return buildToolReply(std::move(result));
    }
    if (name == "game_find_planet_events" && tools.findPlanetEvents) {
        return invokeFindPlanetEvents(arguments, tools);
    }
    if (name == "game_get_planet_cell" && tools.readPlanetCell) {
        return invokeReadPlanetCell(arguments, tools);
    }
    if (name == "game_query_planet_cells" && tools.queryPlanetCells) {
        return invokeQueryPlanetCells(arguments, tools);
    }

    if (name == "game_get_state") {
        if (!arguments.empty()) {
            return buildToolError("This tool takes no arguments.");
        }
    } else if (name == "game_reset") {
        if (const auto* error = tools.reset(arguments)) {
            return buildToolError(error);
        }
    } else if (name == "game_step") {
        if (arguments.size() != 1 || !arguments.contains("seconds") || !arguments["seconds"].is_number()) {
            return buildToolError("Supply one numeric argument named seconds.");
        }
        const double seconds = arguments["seconds"].get<double>();
        if (!std::isfinite(seconds) || seconds < tools.minimumStepSeconds || seconds > tools.maximumStepSeconds) {
            return buildToolError("seconds is outside the range advertised by tools/list.");
        }
        if (const char* error = tools.step(seconds)) {
            return buildToolError(error);
        }
    } else if ((name == "game_transfer_material" || name == "game_coarsen_volume") && tools.materialAction) {
        if (const auto* error = tools.materialAction(arguments, name == "game_coarsen_volume")) {
            return buildToolError(error);
        }
    } else if (name == "game_save_checkpoint" && tools.saveCheckpoint) {
        if (const auto* error = tools.saveCheckpoint(arguments)) {
            return buildToolError(error);
        }
    } else if (name == "game_set_running") {
        if (arguments.size() != 1 || !arguments.contains("running") || !arguments["running"].is_boolean()) {
            return buildToolError("Supply one boolean argument named running.");
        }
        if (const char* error = tools.setRunning(arguments["running"].get<bool>())) {
            return buildToolError(error);
        }
    } else {
        return nullptr;
    }
    auto state = tools.readState();
    return state.is_null() ? buildToolError("Planet probe unavailable.") : buildToolReply(std::move(state));
} catch (const world::BlockReadError& failure) {
    return buildToolError(failure.what());
}

} // namespace derivean::application
