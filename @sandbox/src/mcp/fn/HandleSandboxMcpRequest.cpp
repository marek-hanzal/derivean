#include "mcp/fn/HandleSandboxMcpRequest.hpp"

#include "mcp/fn/InvokeSandboxMcpTool.hpp"
#include "mcp/fn/ListSandboxMcpTools.hpp"

#include <nlohmann/json.hpp>
#include <string>
#include <utility>

namespace derivean::sandbox {
namespace {

using nlohmann::json;

json buildJsonRpcError(const json& requestIdentifier, int errorCode, const char* errorMessage) {
    return {
        {"jsonrpc", "2.0"},
        {"id", requestIdentifier},
        {"error", {{"code", errorCode}, {"message", errorMessage}}},
    };
}

} // namespace

nlohmann::json handleSandboxMcpRequest(std::string_view requestLine, const SandboxMcpTools& tools,
                                       bool& sessionInitialized) {
    bool exceededDepthLimit = false;
    const json parsedRequest = json::parse(
        requestLine,
        [&](int nestingDepth, json::parse_event_t, const json&) {
            exceededDepthLimit = exceededDepthLimit || nestingDepth > 64;
            return !exceededDepthLimit;
        },
        false);
    if (parsedRequest.is_discarded() || exceededDepthLimit) {
        return buildJsonRpcError(nullptr, -32700, "Invalid JSON or nesting limit exceeded.");
    }
    if (!parsedRequest.is_object()) {
        return buildJsonRpcError(nullptr, -32600, "Expected a JSON-RPC object.");
    }

    const auto versionIterator = parsedRequest.find("jsonrpc");
    const auto methodIterator = parsedRequest.find("method");
    if (versionIterator == parsedRequest.end() || *versionIterator != "2.0" || methodIterator == parsedRequest.end() ||
        !methodIterator->is_string()) {
        return buildJsonRpcError(nullptr, -32600, "Malformed JSON-RPC 2.0 request.");
    }

    const auto identifierIterator = parsedRequest.find("id");
    if (identifierIterator == parsedRequest.end()) {
        return nullptr;
    }
    if (!identifierIterator->is_string() && !identifierIterator->is_number_integer()) {
        return buildJsonRpcError(nullptr, -32600, "Request identifier must be string or integer.");
    }

    const json& requestIdentifier = *identifierIterator;
    const std::string& methodName = methodIterator->get_ref<const std::string&>();
    const json requestParams = parsedRequest.value("params", json::object());
    if (!requestParams.is_object()) {
        return buildJsonRpcError(requestIdentifier, -32602, "Request params must be an object.");
    }

    json responsePayload = json::object();
    if (methodName == "initialize") {
        if (sessionInitialized) {
            return buildJsonRpcError(requestIdentifier, -32600, "MCP session is already initialized.");
        }
        const auto protocolIterator = requestParams.find("protocolVersion");
        if (protocolIterator == requestParams.end() || !protocolIterator->is_string()) {
            return buildJsonRpcError(requestIdentifier, -32602, "initialize requires string protocolVersion.");
        }
        std::string negotiatedVersion = protocolIterator->get<std::string>();
        if (negotiatedVersion != "2025-11-25" && negotiatedVersion != "2025-06-18") {
            negotiatedVersion = "2025-11-25";
        }
        responsePayload = {
            {"protocolVersion", negotiatedVersion},
            {"capabilities", {{"tools", json::object()}}},
            {"serverInfo", {{"name", "derivean-sandbox"}, {"version", "1.0.0"}}},
        };
        sessionInitialized = true;
    } else if (methodName == "ping") {
        // Always permitted.
    } else if (!sessionInitialized) {
        return buildJsonRpcError(requestIdentifier, -32000, "Initialize the Sandbox MCP session first.");
    } else if (methodName == "tools/list") {
        responsePayload = listSandboxMcpTools();
    } else if (methodName == "tools/call") {
        const auto nameIterator = requestParams.find("name");
        if (nameIterator == requestParams.end() || !nameIterator->is_string()) {
            return buildJsonRpcError(requestIdentifier, -32602, "tools/call requires string name.");
        }
        const auto argumentsIterator = requestParams.find("arguments");
        if (argumentsIterator != requestParams.end() && !argumentsIterator->is_object()) {
            return buildJsonRpcError(requestIdentifier, -32602, "tools/call arguments must be an object.");
        }
        responsePayload = invokeSandboxMcpTool(requestParams, tools);
        if (responsePayload.is_null()) {
            return buildJsonRpcError(requestIdentifier, -32602, "Unknown Sandbox tool. Discover tools via tools/list.");
        }
    } else {
        return buildJsonRpcError(requestIdentifier, -32601, "Method not found.");
    }

    return {{"jsonrpc", "2.0"}, {"id", requestIdentifier}, {"result", std::move(responsePayload)}};
}

} // namespace derivean::sandbox
