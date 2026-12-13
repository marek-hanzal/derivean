#include "mcp/fn/InvokeMcpTool.hpp"

#include <utility>

namespace derivean::application {

nlohmann::json invokeMcpTool(const nlohmann::json& parameters, const McpTools& tools) {
    using nlohmann::json;
    const auto error = [](const char* message) {
        return json{{"content", json::array({{{"type", "text"}, {"text", message}}})}, {"isError", true}};
    };
    const auto& name = parameters.at("name");
    if (name != "game_get_state" && name != "game_screenshot") {
        if (name.get_ref<const std::string&>().starts_with("game_")) {
            return error("Operation unavailable. This build has no planet. Use tools/list for available operations.");
        }
        return nullptr;
    }
    if (parameters.contains("arguments") && !parameters.at("arguments").empty()) {
        return error("This tool takes no arguments.");
    }
    auto data = name == "game_get_state" ? tools.readState() : tools.screenshot();
    if (data.is_null()) {
        return error("No complete image available. Check the graphics device or wait for the first frame.");
    }
    return {{"content", json::array({{{"type", "text"}, {"text", data.dump()}}})},
            {"structuredContent", std::move(data)}};
}

} // namespace derivean::application
