#include "mcp/fn/ListMcpTools.hpp"
#include "mcp/constant/PlanetLayers.hpp"
#include "planet-run/schema/Configuration.hpp"

namespace derivean::application {
namespace {
using nlohmann::json;

json definitions() {
    json tools = json::array();
    const auto add = [&](const char* name, const char* description, const json& properties = json::object(),
                         bool optional = false) -> json& {
        json schema{{"type", "object"}, {"properties", properties}, {"additionalProperties", false}};
        if (properties.contains("screen") && properties.contains("positionMeters") && !properties.contains("enabled")) {
            schema["not"] = {{"required", {"positionMeters", "screen"}}};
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
        return tools.back().at("inputSchema");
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
    const json previousDiagnosticsCursor{
        {"type", "object"},
        {"additionalProperties", false},
        {"required", {"runIdentity", "revision", "timeMode"}},
        {"properties",
         {{"runIdentity", integer},
          {"revision", integer},
          {"timeMode", {{"type", "string"}, {"enum", {"deepTime", "dayTime"}}}}}},
        {"description", "Optional cursor returned by the preceding diagnostic read on this game instance."}};
    add("game_get_planet_diagnostics",
        "Read the current committed inventory and latest confirmed physical interval. "
        "Pass the prior cursor as previous to detect any gap. This does not advance the run.",
        {{"previous", previousDiagnosticsCursor}}, true);
    add("game_screenshot",
        "Save the submitted image and its own sample identity. Open the local PNG before reading state.");
    auto& start =
        add("game_start_planet", "Start a new run with 200, 800 or 3200 initial volumes. Poll game_get_state.",
            {{"seed", integer},
             {"surfaceRefinements", {{"type", "integer"}, {"enum", {0, 1, 2}}}},
             {"stepCount", integer},
             {"targetStep", integer}});
    start["properties"]["mixingAmplitude"] = {
        {"type", "number"},
        {"minimum", 0},
        {"maximum", 1},
        {"default", engine::planetRun::Configuration{}.mixingAmplitude},
        {"description", "Initial composition mixing. Zero preserves the unmixed planet."}};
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
    const json positiveDistance{{"type", "number"}, {"exclusiveMinimum", 0}};
    auto& query = add("game_query",
                      "Inspect planet XYZ in meters, normalized screen XY from top left, or the current selection. "
                      "Set halfWidthMeters to integrate over a cube or radiusMeters to find the matter volumes "
                      "intersecting a sphere. "
                      "Signed height is relative to the equal-volume sphere. Depth zero is the material surface.",
                      selection, true)["properties"];
    query["halfWidthMeters"] = positiveDistance;
    query["radiusMeters"] = positiveDistance;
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
    const json signedInteger{
        {"oneOf",
         json::array({{{"type", "string"}, {"pattern", "^(0|-?[1-9][0-9]{0,18})$"}},
                      {{"type", "integer"}, {"minimum", -9007199254740991LL}, {"maximum", 9007199254740991LL}}})},
        {"description", "Signed 64-bit index. Use a decimal string for full precision."}};
    const json voxelCoordinates{{"type", "array"}, {"items", signedInteger}, {"minItems", 3}, {"maxItems", 3}};
    const json pair{{"type", "array"}, {"items", number}, {"minItems", 2}, {"maxItems", 2}};
    auto& localView =
        add("game_set_local_view",
            "Apply one local terrain action. Use enabled to enter or return to the globe or cut, or enter at "
            "positionMeters. "
            "Orbit by horizontal and vertical radians, magnify by zoomFactor, or pan right and up in meters. "
            "Use flight true to fly from the selected surface, false to return. In flight, turn right and up with "
            "lookRadians, adjust speed by speedDoublings, or give signed forward, right and outward flySeconds. "
            "Use flyToSurface with the submitted crosshair or map selection. "
            "Use screen to select a site, or daylight to change direct sunlight.",
            {{"enabled", boolean},
             {"positionMeters", position},
             {"flight", boolean},
             {"flyToSurface", {{"type", "string"}, {"enum", {"crosshair", "map"}}}},
             {"lookRadians", pair},
             {"speedDoublings", number},
             {"flySeconds", {{"type", "array"}, {"items", number}, {"minItems", 3}, {"maxItems", 3}}},
             {"orbitRadians", pair},
             {"zoomFactor", {{"type", "number"}, {"exclusiveMinimum", 0}}},
             {"panMeters", pair},
             {"daylight", boolean},
             {"screen", screen}},
            true);
    localView["minProperties"] = 1;
    localView["maxProperties"] = 1;
    add("game_query_local",
        "Read voxel and collision results along a normalized viewport ray (default: center), "
        "or inspect a signed native voxel index within the loaded regions without moving the view.",
        {{"screen", screen}, {"voxelCoordinates", voxelCoordinates}},
        true)["not"] = {{"required", {"voxelCoordinates", "screen"}}};
    return {{"tools", std::move(tools)}};
}
} // namespace

const nlohmann::json& listMcpTools() {
    static const auto tools = definitions();
    return tools;
}
} // namespace derivean::application
