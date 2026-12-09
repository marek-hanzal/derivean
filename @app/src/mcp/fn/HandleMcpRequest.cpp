// 256 lines. Tool schemas, validation and dispatch stay together so advertised bounds match accepted requests.
#include "mcp/fn/HandleMcpRequest.hpp"
#include "post-impact-covered-melt/constant/PostImpactCoveredMeltLimits.hpp"

#include "planet-event/fn/QueryPlanetEvents.hpp"

#include <cmath>
#include <string>

namespace derivean::application {
namespace {

using nlohmann::json;

constexpr double defaultEventMinimumDisplacementMeters = 0.001;

json errorReply(const json& identifier, int code, const char* message) {
    return {{"jsonrpc", "2.0"}, {"id", identifier}, {"error", {{"code", code}, {"message", message}}}};
}

json toolReply(json state) {
    return {
        {"content", json::array({{{"type", "text"}, {"text", state.dump()}}})},
        {"structuredContent", std::move(state)},
    };
}

json toolError(const char* message) {
    return {{"content", json::array({{{"type", "text"}, {"text", message}}})}, {"isError", true}};
}

json toolDefinition(const char* name, std::string description, json properties = json::object(),
    json required = json::array()) {
    return {
        {"name", name}, {"description", std::move(description)},
        {"inputSchema", {{"type", "object"}, {"properties", std::move(properties)},
            {"required", std::move(required)}, {"additionalProperties", false}}},
    };
}

json listTools(const McpTools& tools) {
    auto definitions = json::array({
        toolDefinition("game_get_state",
            std::string("Read the accepted scene state and physical measurements in SI units. "
                "elapsedSeconds is the age of the readings. When status is computing, targetSeconds is the queued age. "
                "Poll until computing ends after a step. ") + tools.readingsDescription),
        toolDefinition("game_step",
            "Pause live time and queue an advance from the accepted time. Returns the current state and queued target. "
            "Poll game_get_state until complete before sending another step. The lab rounds to its nearest fixed tick "
            "and may stop early when fully solid.",
            {{"seconds", {{"type", "number"}, {"minimum", tools.minimumStepSeconds}, {"maximum", tools.maximumStepSeconds},
                {"description", "Duration to advance, in simulation seconds."}}}},
            {"seconds"}),
        toolDefinition("game_set_running",
            tools.setLabProfile ?
                "Set live time on or off. Pausing also cancels the rest of a queued lab step. Resume is accepted when the lab is idle and still mobile." :
                "Set live time on or off. Pausing lets any already queued planet step finish.",
            {{"running", {{"type", "boolean"}, {"description", "True to run, false to pause."}}}},
            {"running"}),
        toolDefinition("game_reset",
            "Cancel pending work and reset the simulation clock to zero, paused, preserving the selected initial seed or lab profile. "
            "Returns the resulting scene state."),
    });
    if (tools.setLabProfile) {
        definitions.push_back(toolDefinition("game_set_lab_profile",
            "Select the initial surface profile and reset the free-surface lab to zero, paused. "
            "Raised and flat use the cooling channel. Covered starts flow below a prepared elastic lid, and covered_flat starts at rest.",
            {{"profile", {{"type", "string"}, {"enum", {"raised", "flat", "covered", "covered_flat"}}}}}, {"profile"}));
    }
    if (tools.findPlanetEvents) {
        definitions.push_back(toolDefinition("game_find_planet_events",
            "Find fractures and terrain movement in the last accepted planetary snapshot. Filter on absolute physical "
            "displacement before voxel rounding. Results include stable site identifiers within the seed, "
            "geographic coordinates, depth at fracture, and the current signed voxel step. "
            "Terrain movement is a current observation and has no separate fracture timestamp.",
            {{"minimumDisplacementMeters", {{"type", "number"}, {"minimum", 0.0},
                {"default", defaultEventMinimumDisplacementMeters}}},
             {"kind", {{"type", "string"}, {"enum", {"crust_fracture", "terrain_movement"}}}}}));
    }
    if (tools.resetMeltTransfer && tools.advanceMeltTransfer) {
        definitions.push_back(toolDefinition("game_set_melt_transfer_profile",
            "Reset the closed year-zero trial on one planetary edge. Raised redistributes liquid toward the first region. "
            "Equal releases both sides at the same level. The planet clock is independent.",
            {{"profile", {{"type", "string"}, {"enum", {"equal", "raised"}}}}}, {"profile"}));
        definitions.push_back(toolDefinition("game_step_melt_transfer",
            "Advance the one-edge melt trial by the requested duration, up to one period from release.",
            {{"seconds", {{"type", "number"}, {"exclusiveMinimum", 0.0}}}}, {"seconds"}));
    }
    if (tools.resetCoveredMelt && tools.advanceCoveredMelt) {
        definitions.push_back(toolDefinition("game_set_covered_melt_profile",
            "Capture the eligible liquid layer under solid cover from the last published planet. The load profiles "
            "redistribute a small amount of its existing liquid before the release.",
            {{"profile", {{"type", "string"}, {"enum", {"equal", "load_first", "load_second"}}}}}, {"profile"}));
        definitions.push_back(toolDefinition("game_step_covered_melt",
            "Advance the captured pressure-driven release up to the first point of equal pressure.",
            {{"seconds", {{"type", "number"}, {"exclusiveMinimum", 0.0}}}}, {"seconds"}));
    }
    if (tools.applyCoveredMelt) definitions.push_back(toolDefinition("game_apply_covered_melt",
        "Apply the prepared load and pressure release to the planet over the captured duration. The world clock advances."));
    return {{"tools", std::move(definitions)}};
}

json findPlanetEvents(const json& arguments, const McpTools& tools) {
    double minimumMeters = defaultEventMinimumDisplacementMeters;
    std::optional<engine::planetEvent::PlanetEventKind> kind;
    for (const auto& [key, value] : arguments.items()) {
        if (key == "minimumDisplacementMeters" && value.is_number()) {
            minimumMeters = value.get<double>();
            if (!std::isfinite(minimumMeters) || minimumMeters < 0.0) {
                return toolError("minimumDisplacementMeters must be finite and nonnegative.");
            }
        } else if (key == "kind" && value.is_string()) {
            kind = engine::planetEvent::parsePlanetEventKind(value.get_ref<const std::string&>());
            if (!kind) return toolError("kind must be crust_fracture or terrain_movement.");
        } else {
            return toolError("Supported arguments are numeric minimumDisplacementMeters and optional string kind.");
        }
    }
    return toolReply(tools.findPlanetEvents(minimumMeters, kind));
}

json callTool(const json& parameters, const McpTools& tools) {
    const auto& name = parameters.at("name");
    const auto arguments = parameters.value("arguments", json::object());

    if (name == "game_find_planet_events" && tools.findPlanetEvents) return findPlanetEvents(arguments, tools);

    if (name == "game_get_state" || name == "game_reset") {
        if (!arguments.empty()) return toolError("This tool takes no arguments.");
        if (name == "game_reset") tools.reset();
    } else if (name == "game_apply_covered_melt" && tools.applyCoveredMelt) {
        if (!arguments.empty()) return toolError("This tool takes no arguments.");
        if (const char* error = tools.applyCoveredMelt()) return toolError(error);
    } else if (name == "game_step") {
        if (arguments.size() != 1 || !arguments.contains("seconds") || !arguments["seconds"].is_number()) {
            return toolError("Supply one numeric argument named seconds.");
        }
        const double seconds = arguments["seconds"].get<double>();
        if (!std::isfinite(seconds) || seconds < tools.minimumStepSeconds || seconds > tools.maximumStepSeconds) {
            return toolError("seconds is outside the range advertised by tools/list.");
        }
        if (const char* error = tools.step(seconds)) return toolError(error);
    } else if (name == "game_set_running") {
        if (arguments.size() != 1 || !arguments.contains("running") || !arguments["running"].is_boolean()) {
            return toolError("Supply one boolean argument named running.");
        }
        if (const char* error = tools.setRunning(arguments["running"].get<bool>())) return toolError(error);
    } else if (name == "game_set_lab_profile" && tools.setLabProfile) {
        if (arguments.size() != 1 || !arguments.contains("profile") || !arguments["profile"].is_string()) {
            return toolError("Supply one string argument named profile.");
        }
        const auto& requestedProfile = arguments["profile"].get_ref<const std::string&>();
        std::optional<FreeSurfaceLabProfile> profile;
        if (requestedProfile == "raised") profile = FreeSurfaceLabProfile::Raised;
        else if (requestedProfile == "flat") profile = FreeSurfaceLabProfile::Flat;
        else if (requestedProfile == "covered") profile = FreeSurfaceLabProfile::Covered;
        else if (requestedProfile == "covered_flat") profile = FreeSurfaceLabProfile::CoveredFlat;
        if (!profile) return toolError("Profile must be raised, flat, covered, or covered_flat.");
        if (!tools.setLabProfile(*profile)) return toolError("Could not prepare that free-surface profile.");
    } else if (name == "game_set_melt_transfer_profile" && tools.resetMeltTransfer) {
        if (arguments.size() != 1 || !arguments.contains("profile") ||
            (arguments["profile"] != "equal" && arguments["profile"] != "raised")) {
            return toolError("Supply one profile named equal or raised.");
        }
        if (!tools.resetMeltTransfer(arguments["profile"] == "raised")) return toolError("Could not reset the melt transfer trial.");
    } else if ((name == "game_step_melt_transfer" && tools.advanceMeltTransfer) ||
        (name == "game_step_covered_melt" && tools.advanceCoveredMelt)) {
        if (arguments.size() != 1 || !arguments.contains("seconds") || !arguments["seconds"].is_number()) {
            return toolError("Supply one numeric argument named seconds.");
        }
        const double seconds = arguments["seconds"].get<double>();
        if (!std::isfinite(seconds) || seconds <= 0.0) return toolError("seconds must be finite and positive.");
        if (name == "game_step_melt_transfer" && !tools.advanceMeltTransfer(seconds))
            return toolError("The trial cannot advance. Reset it if it reached one period.");
        if (name == "game_step_covered_melt" && !tools.advanceCoveredMelt(seconds))
            return toolError("The covered melt release is unavailable or has reached pressure balance.");
    } else if (name == "game_set_covered_melt_profile" && tools.resetCoveredMelt) {
        if (arguments.size() != 1 || !arguments.contains("profile") || !arguments["profile"].is_string()) {
            return toolError("Supply one profile named equal, load_first, or load_second.");
        }
        const auto& profile = arguments["profile"];
        constexpr double fraction = simulation::postImpact::coveredMeltControlMassFraction;
        double load = 0.0;
        if (profile == "load_first") load = fraction;
        else if (profile == "load_second") load = -fraction;
        else if (profile != "equal") return toolError("Profile must be equal, load_first, or load_second.");
        if (!tools.resetCoveredMelt(load)) return toolError("The current planet snapshot has no eligible covered melt release.");
    } else {
        return nullptr;
    }
    return toolReply(tools.readState());
}

} // namespace

nlohmann::json handleMcpRequest(std::string_view line, const McpTools& tools, bool& initialized) {
    bool depthExceeded = false;
    const auto request = json::parse(line, [&](int depth, json::parse_event_t, const json&) {
        depthExceeded = depthExceeded || depth > 64;
        return !depthExceeded;
    }, false);
    if (request.is_discarded() || depthExceeded) return errorReply(nullptr, -32700, "Invalid JSON or message limit exceeded.");
    if (!request.is_object()) return errorReply(nullptr, -32600, "Expected a single JSON-RPC request.");
    const auto identifier = request.find("id");
    const auto version = request.find("jsonrpc");
    const auto method = request.find("method");
    if (version == request.end() || *version != "2.0" || method == request.end() || !method->is_string()) {
        return errorReply(nullptr, -32600, "Invalid JSON-RPC request.");
    }
    if (identifier == request.end()) return nullptr; // Notifications have no reply and never execute a game command.
    if (!identifier->is_string() && !identifier->is_number_integer()) {
        return errorReply(nullptr, -32600, "Request id must be a string or integer.");
    }

    const auto parameters = request.value("params", json::object());
    if (!parameters.is_object()) return errorReply(*identifier, -32602, "params must be an object.");
    json result = json::object();
    if (*method == "initialize") {
        if (initialized) return errorReply(*identifier, -32600, "This client has already initialized.");
        auto versionRequested = parameters.find("protocolVersion");
        if (versionRequested == parameters.end() || !versionRequested->is_string()) {
            return errorReply(*identifier, -32602, "initialize requires protocolVersion.");
        }
        auto protocolVersion = versionRequested->get<std::string>();
        if (protocolVersion != "2025-11-25" && protocolVersion != "2025-06-18") {
            protocolVersion = "2025-11-25";
        }
        result = {{"protocolVersion", protocolVersion}, {"capabilities", {{"tools", json::object()}}},
            {"serverInfo", {{"name", "derivean"}, {"version", "1.0.0"}}}};
        initialized = true;
    } else if (*method == "ping") {
        // Ping is valid during initialization.
    } else if (!initialized) {
        return errorReply(*identifier, -32000, "Initialize this MCP session first.");
    } else if (*method == "tools/list") {
        result = listTools(tools);
    } else if (*method == "tools/call") {
        const auto name = parameters.find("name");
        if (name == parameters.end() || !name->is_string()) {
            return errorReply(*identifier, -32602, "tools/call requires a tool name.");
        }
        const auto arguments = parameters.find("arguments");
        if (arguments != parameters.end() && !arguments->is_object()) {
            return errorReply(*identifier, -32602, "Tool arguments must be an object.");
        }
        result = callTool(parameters, tools);
        if (result.is_null()) {
            return errorReply(*identifier, -32602, "Unknown tool in this scene. Discover available tools with tools/list.");
        }
    } else {
        return errorReply(*identifier, -32601, "Method not found.");
    }
    return {{"jsonrpc", "2.0"}, {"id", *identifier}, {"result", std::move(result)}};
}

} // namespace derivean::application
