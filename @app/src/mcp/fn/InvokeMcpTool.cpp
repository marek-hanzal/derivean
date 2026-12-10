#include "mcp/fn/InvokeMcpTool.hpp"

#include "planet-cell-mcp/constant/PlanetCellMcpLimits.hpp"
#include "planet-cell-mcp/fn/PlanetCellQueryFieldOperations.hpp"
#include "planet-event-mcp/constant/PlanetEventMcpLimits.hpp"
#include "planet-event/fn/QueryPlanetEvents.hpp"
#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"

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

bool parseNonNegativeIntegerArgument(const json& value, std::uint64_t maximumValue, std::uint64_t& parsedValueOut) {
    if (value.is_number_unsigned()) {
        const auto parsed = value.get<std::uint64_t>();
        if (parsed > maximumValue) {
            return false;
        }
        parsedValueOut = parsed;
        return true;
    }
    if (value.is_number_integer()) {
        const auto parsed = value.get<std::int64_t>();
        if (parsed < 0 || static_cast<std::uint64_t>(parsed) > maximumValue) {
            return false;
        }
        parsedValueOut = static_cast<std::uint64_t>(parsed);
        return true;
    }
    if (value.is_number_float()) {
        // JSON Schema "integer" accepts zero-fractional numbers such as 1.0 and 1e0.
        const double floatValue = value.get<double>();
        if (!std::isfinite(floatValue) || floatValue < 0.0 || std::trunc(floatValue) != floatValue ||
            floatValue > static_cast<double>(maximumValue)) {
            return false;
        }
        const auto converted = static_cast<std::uint64_t>(floatValue);
        if (converted > maximumValue || static_cast<double>(converted) != floatValue) {
            return false;
        }
        parsedValueOut = converted;
        return true;
    }
    return false;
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
            return buildToolError(
                "Supported arguments are either integer cellIndex or numeric latitudeDegrees and longitudeDegrees.");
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
                return buildToolError("field must be one of the secular cell fields advertised by tools/list.");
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
        } else if (key == "verticalFlow" && value.is_string()) {
            const auto parsedFilter = parsePlanetCellVerticalFlowFilter(value.get_ref<const std::string&>());
            if (!parsedFilter) {
                return buildToolError("verticalFlow must be any, upwelling, or downwelling.");
            }
            request.verticalFlowFilter = *parsedFilter;
        } else {
            return buildToolError(
                "Supported arguments are field and optional order, limit, minimumValue, maximumValue, verticalFlow.");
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

nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools) {
    const auto& name = parameters.at("name");
    const auto arguments = parameters.value("arguments", json::object());

    if (name == "game_find_planet_events" && tools.findPlanetEvents) {
        return invokeFindPlanetEvents(arguments, tools);
    }
    if (name == "game_get_planet_cell" && tools.readPlanetCell) {
        return invokeReadPlanetCell(arguments, tools);
    }
    if (name == "game_query_planet_cells" && tools.queryPlanetCells) {
        return invokeQueryPlanetCells(arguments, tools);
    }

    if (name == "game_get_state" || name == "game_reset") {
        if (!arguments.empty()) {
            return buildToolError("This tool takes no arguments.");
        }
        if (name == "game_reset") {
            tools.reset();
        }
    } else if (name == "game_apply_covered_melt" && tools.applyCoveredMelt) {
        if (!arguments.contains("massFraction") || !arguments["massFraction"].is_number() ||
            arguments.size() != (arguments.contains("releaseFraction") ? 2U : 1U) ||
            (arguments.contains("releaseFraction") && !arguments["releaseFraction"].is_number())) {
            return buildToolError("Supply numeric massFraction and optional numeric releaseFraction.");
        }
        const double massFraction = arguments["massFraction"].get<double>();
        const double releaseFraction = arguments.value("releaseFraction", 1.0);
        if (!std::isfinite(massFraction) ||
            std::abs(massFraction) > simulation::postImpact::coveredMeltControlMassFraction ||
            !std::isfinite(releaseFraction) || releaseFraction < 0.0 || releaseFraction > 1.0) {
            return buildToolError("The fractions are outside the ranges advertised by tools/list.");
        }
        if (const char* error = tools.applyCoveredMelt(massFraction, releaseFraction)) {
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
    return buildToolReply(tools.readState());
}

} // namespace derivean::application
