#include "mcp/fn/ListMcpTools.hpp"

namespace derivean::application {

nlohmann::json listMcpTools() {
    using nlohmann::json;
    const json inputs{{"type", "object"}, {"properties", json::object()}, {"additionalProperties", false}};
    return {{"tools",
             json::array({{{"name", "game_get_state"},
                           {"description", "Read application mode and world availability."},
                           {"inputSchema", inputs}},
                          {{"name", "game_screenshot"},
                           {"description", "Save the desktop interface as a local PNG. Requires a graphics device."},
                           {"inputSchema", inputs}}})}};
}

} // namespace derivean::application
