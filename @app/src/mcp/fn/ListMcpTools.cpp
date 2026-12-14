#include "mcp/fn/ListMcpTools.hpp"
#include "mcp/constant/PlanetLayers.hpp"

namespace derivean::application {
namespace {
using nlohmann::json;

json definitions() {
    json tools = json::array();
    const auto add = [&](const char* name, const char* description, const json& properties = json::object(),
                         bool optional = false) {
        json schema{{"type", "object"}, {"properties", properties}, {"additionalProperties", false}};
        if (properties.contains("screen")) {
            schema["not"] = {{"required", {"screen", "positionMeters"}}};
        }
        if (properties.contains("layer")) {
            schema["minProperties"] = 1;
        }
        if (!optional && !properties.empty()) {
            for (const auto& property : properties.items()) {
                schema["required"].push_back(property.key());
            }
        }
        tools.push_back({{"name", name}, {"description", description}, {"inputSchema", std::move(schema)}});
    };
    const json integer{
        {"oneOf", json::array({{{"type", "string"}, {"pattern", "^(0|[1-9][0-9]{0,19})$"}},
                               {{"type", "integer"}, {"minimum", 0}, {"maximum", 9007199254740991ULL}}})},
        {"description", "Unsigned 64-bit integer. Use a decimal string for full precision."}};
    const json number{{"type", "number"}};
    const json boolean{{"type", "boolean"}};
    const json position{{"type", "array"}, {"items", number}, {"minItems", 3}, {"maxItems", 3}};
    const json screen{{"type", "array"},
                      {"minItems", 2},
                      {"maxItems", 2},
                      {"items", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}}};
    json layer{{"type", "string"}};
    for (const auto& entry : planetLayers) {
        layer["enum"].push_back(entry.second);
    }
    add("game_get_state", "Read worldAvailable, the committed sample, requested target and last presented image.");
    add("game_screenshot",
        "Save the submitted image and its own sample identity. Open the local PNG before reading state.");
    add("game_start_planet", "Start a new run. Choose 0, 1 or 2 for 200, 800 or 3200 volumes. Poll game_get_state.",
        {{"seed", integer},
         {"surfaceRefinements", {{"type", "integer"}, {"enum", {0, 1, 2}}}},
         {"stepCount", integer},
         {"targetStep", integer}});
    add("game_advance", "Advance by positive main steps from the observed run and revision, capped at stepCount.",
        {{"steps", integer}, {"runIdentity", integer}, {"revision", integer}});
    add("game_run_to", "Run forward to the given main step.", {{"targetStep", integer}});
    add("game_pause", "Request a pause at a committed boundary. Wait for phase paused.");
    add("game_resume", "Continue toward the retained target.");
    add("game_enter_day_time", "Enter Day Time explicitly at the final Deep Time boundary without adding time.");
    add("game_advance_day_time", "In Day Time advance by numerator / denominator seconds from the observed revision.",
        {{"numerator", integer}, {"denominator", integer}, {"runIdentity", integer}, {"revision", integer}});
    const json slot{{"type", "string"},
                    {"minLength", 1},
                    {"maxLength", 32},
                    {"pattern", "^[a-z0-9_-]+$"},
                    {"description", "Named slot with lowercase ASCII letters, digits, hyphens or underscores. "
                                    "Omit for the desktop slot."}};
    add("game_save_planet", "Save the last committed planet. Poll storage.operationNumber and phase in game_get_state.",
        {{"slot", slot}}, true);
    add("game_load_planet", "Open a saved planet at its paused boundary. Poll storage in game_get_state.",
        {{"slot", slot}}, true);
    json selection{{"positionMeters", position}, {"screen", screen}};
    add("game_query",
        "Inspect planet XYZ in meters, normalized screen XY from top left, or the current selection. "
        "Signed height is relative to the equal-volume sphere. Depth zero is the material surface.",
        selection, true);
    selection.update({{"longitudeRadians", number},
                      {"latitudeRadians", number},
                      {"zoom", number},
                      {"daylight", boolean},
                      {"layer", layer},
                      {"section", boolean},
                      {"sectionAngleRadians", number},
                      {"sectionZoom", number},
                      {"depthMeters", number},
                      {"inspectorVisible", boolean}});
    add("game_set_view",
        "Edit the player view. Choose a fixed position or normalized screen XY. "
        "Set section true for a cut, false for the globe.",
        selection, true);
    return {{"tools", std::move(tools)}};
}
} // namespace

const nlohmann::json& listMcpTools() {
    static const auto tools = definitions();
    return tools;
}
} // namespace derivean::application
