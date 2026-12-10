#include "mcp/fn/HandleMcpRequest.hpp"

#include "mcp/fn/InvokeMcpTool.hpp"
#include "mcp/fn/ListMcpTools.hpp"

#include <string>
#include <utility>

namespace derivean::application {
namespace {

using nlohmann::json;

json errorReply(const json& identifier, int code, const char* message) {
    return {{"jsonrpc", "2.0"}, {"id", identifier}, {"error", {{"code", code}, {"message", message}}}};
}

} // namespace

nlohmann::json handleMcpRequest(std::string_view line, const McpTools& tools, bool& initialized) {
    bool depthExceeded = false;
    const auto request = json::parse(
        line,
        [&](int depth, json::parse_event_t, const json&) {
            depthExceeded = depthExceeded || depth > 64;
            return !depthExceeded;
        },
        false);
    if (request.is_discarded() || depthExceeded) {
        return errorReply(nullptr, -32700, "Invalid JSON or message limit exceeded.");
    }
    if (!request.is_object()) {
        return errorReply(nullptr, -32600, "Expected a single JSON-RPC request.");
    }
    const auto identifier = request.find("id");
    const auto version = request.find("jsonrpc");
    const auto method = request.find("method");
    if (version == request.end() || *version != "2.0" || method == request.end() || !method->is_string()) {
        return errorReply(nullptr, -32600, "Invalid JSON-RPC request.");
    }
    if (identifier == request.end()) {
        return nullptr; // Notifications have no reply and never execute a game command.
    }
    if (!identifier->is_string() && !identifier->is_number_integer()) {
        return errorReply(nullptr, -32600, "Request id must be a string or integer.");
    }

    const auto parameters = request.value("params", json::object());
    if (!parameters.is_object()) {
        return errorReply(*identifier, -32602, "params must be an object.");
    }
    json result = json::object();
    if (*method == "initialize") {
        if (initialized) {
            return errorReply(*identifier, -32600, "This client has already initialized.");
        }
        auto versionRequested = parameters.find("protocolVersion");
        if (versionRequested == parameters.end() || !versionRequested->is_string()) {
            return errorReply(*identifier, -32602, "initialize requires protocolVersion.");
        }
        auto protocolVersion = versionRequested->get<std::string>();
        if (protocolVersion != "2025-11-25" && protocolVersion != "2025-06-18") {
            protocolVersion = "2025-11-25";
        }
        result = {{"protocolVersion", protocolVersion},
                  {"capabilities", {{"tools", json::object()}}},
                  {"serverInfo", {{"name", "derivean"}, {"version", "1.0.0"}}}};
        initialized = true;
    } else if (*method == "ping") {
        // Ping is valid during initialization.
    } else if (!initialized) {
        return errorReply(*identifier, -32000, "Initialize this MCP session first.");
    } else if (*method == "tools/list") {
        result = listMcpTools(tools);
    } else if (*method == "tools/call") {
        const auto name = parameters.find("name");
        if (name == parameters.end() || !name->is_string()) {
            return errorReply(*identifier, -32602, "tools/call requires a tool name.");
        }
        const auto arguments = parameters.find("arguments");
        if (arguments != parameters.end() && !arguments->is_object()) {
            return errorReply(*identifier, -32602, "Tool arguments must be an object.");
        }
        result = invokeMcpTool(parameters, tools);
        if (result.is_null()) {
            return errorReply(*identifier, -32602,
                              "Unknown tool in this scene. Discover available tools with tools/list.");
        }
    } else {
        return errorReply(*identifier, -32601, "Method not found.");
    }
    return {{"jsonrpc", "2.0"}, {"id", *identifier}, {"result", std::move(result)}};
}

} // namespace derivean::application
