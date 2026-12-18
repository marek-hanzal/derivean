#include "mcp/fn/ListMcpTools.hpp"

#include "mcp/constant/PlanetLayers.hpp"
#include "planet-initialization/schema/PhysicsStage.hpp"
#include "planet-run/constant/InitialPointCount.hpp"

#include <utility>

namespace derivean::application {
namespace {

using nlohmann::json;

json definitions() {
    const json integer{
        {"oneOf", json::array({{{"type", "string"}, {"pattern", "^(0|[1-9][0-9]{0,19})$"}},
                               {{"type", "integer"}, {"minimum", 0}, {"maximum", 9007199254740991LL}}})},
        {"description", "Unsigned 64-bit integer. Use a decimal string for values above 9007199254740991."}};
    const json number{{"type", "number"}};
    const json boolean{{"type", "boolean"}};
    const json position{{"type", "array"}, {"items", number}, {"minItems", 3}, {"maxItems", 3}};
    const json screen{
        {"type", "array"},
        {"items", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}},
        {"minItems", 2},
        {"maxItems", 2},
    };
    json layers = json::array();
    for (const auto& [layer, name] : planetLayers) {
        layers.push_back(name);
    }
    const json layer{{"type", "string"}, {"enum", std::move(layers)}};
    json vectorOverlays = json::array();
    for (const auto& [mode, name] : planetVectorOverlays) {
        vectorOverlays.push_back(name);
    }
    const json vectorOverlay{{"type", "string"}, {"enum", std::move(vectorOverlays)}};

    json tools = json::array();
    const auto add = [&](std::string_view name, std::string_view description, json properties = json::object(),
                         bool optional = false) -> json& {
        json schema{{"type", "object"}, {"additionalProperties", false}, {"properties", std::move(properties)}};
        if (!optional && !schema["properties"].empty()) {
            json required = json::array();
            for (const auto& [key, _] : schema["properties"].items()) {
                required.push_back(key);
            }
            schema["required"] = std::move(required);
        }
        return tools.emplace_back(
            json{{"name", name}, {"description", description}, {"inputSchema", std::move(schema)}});
    };

    add("game_get_state", "Read current planet state, clock and view.");
    const json cursor{
        {"type", "object"},
        {"additionalProperties", false},
        {"required", {"runIdentity", "revision", "timeMode"}},
        {"properties",
         {{"runIdentity", integer},
          {"revision", integer},
          {"timeMode", {{"type", "string"}, {"enum", {"deepTime", "dayTime"}}}}}},
    };
    add("game_get_planet_diagnostics",
        "Read whole-planet mass, energy, thermodynamic and gravity diagnostics for the committed boundary.",
        {{"previous", cursor}}, true);
    add("game_screenshot", "Capture the current presented image as PNG and return its path and metadata.");

    auto& start = add("game_start_planet", "Start a new Voronoi planetary run.",
                      {{"seed", integer},
                       {"surfaceRefinements",
                        {{"type", "integer"},
                         {"minimum", engine::planetRun::minimumSubdivisionLevel()},
                         {"maximum", engine::planetRun::maximumSubdivisionLevel()}}},
                       {"stepCount", integer},
                       {"targetStep", integer}},
                      false);
    start["inputSchema"]["properties"]["mixingAmplitude"] = {
        {"type", "number"}, {"minimum", 0}, {"maximum", 1}, {"default", 0.05}};
    json physicsStageNames = json::array();
    for (std::uint8_t stageIndex = simulation::planetInitialization::minimumPhysicsStageValue;
         stageIndex <= simulation::planetInitialization::maximumPhysicsStageValue; ++stageIndex) {
        physicsStageNames.push_back(simulation::planetInitialization::physicsStageKey(
            static_cast<simulation::planetInitialization::PhysicsStage>(stageIndex)));
    }
    start["inputSchema"]["properties"]["physicsStage"] = {
        {"oneOf", json::array({{{"type", "integer"},
                                {"minimum", simulation::planetInitialization::minimumPhysicsStageValue},
                                {"maximum", simulation::planetInitialization::maximumPhysicsStageValue}},
                               {{"type", "string"}, {"enum", std::move(physicsStageNames)}}})},
        {"default", simulation::planetInitialization::maximumPhysicsStageValue},
        {"description",
         "Bottom-up planetary physics verification stage (0..6 or named enum; defaults to 6 / fullImpacts)."},
    };

    add("game_advance", "Advance Deep Time by a positive step count from the observed revision.",
        {{"steps", integer}, {"runIdentity", integer}, {"revision", integer}});
    add("game_run_to", "Run Deep Time to a specific target step.", {{"targetStep", integer}});
    add("game_pause", "Pause an active planet calculation at the next boundary.");
    add("game_resume", "Resume a paused Deep Time target.");
    add("game_enter_day_time", "Enter Day Time at any paused Deep Time epoch.");
    add("game_return_to_deep_time", "Return from paused Day Time to Deep Time at the current exact clock.");
    add("game_advance_day_time", "In Day Time advance by numerator / denominator seconds from the observed revision.",
        {{"numerator", integer}, {"denominator", integer}, {"runIdentity", integer}, {"revision", integer}});

    const json slot{
        {"type", "string"},
        {"minLength", 1},
        {"maxLength", 32},
        {"pattern", "^[a-z0-9_-]+$"},
        {"description", "Named slot with lowercase ASCII letters, digits, hyphens or underscores."},
    };
    add("game_save_planet", "Temporarily disabled while migrating to first-class history persistence.",
        {{"slot", slot}}, true);
    add("game_load_planet", "Temporarily disabled while migrating to first-class history persistence.",
        {{"slot", slot}}, true);

    json queryProperties{
        {"positionMeters", position},
        {"screen", screen},
        {"depthMeters", {{"type", "number"}, {"minimum", 0}}},
        {"radiusMeters", {{"type", "number"}, {"exclusiveMinimum", 0}}},
    };
    add("game_query",
        "Inspect planet XYZ in meters, normalized screen XY, or the current selection. Optional depthMeters and "
        "radiusMeters query radial depth or Sphere-BVH columns.",
        std::move(queryProperties), true);

    json viewProperties{
        {"positionMeters", position},
        {"screen", screen},
        {"longitudeRadians", number},
        {"latitudeRadians", number},
        {"zoom", number},
        {"flatMap", boolean},
        {"showGrid", boolean},
        {"daylight", boolean},
        {"layer", layer},
        {"vectorOverlay", vectorOverlay},
        {"depthMeters", {{"type", "number"}, {"minimum", 0}}},
        {"inspectorVisible", boolean},
    };
    add("game_set_view",
        "Edit orbital camera, 2:1 flat map, Voronoi grid, diagnostic layer, vector arrow overlay, or inspected site.",
        std::move(viewProperties), true);

    const json unitAxis{{"type", "number"}, {"minimum", -1}, {"maximum", 1}};
    const json flashlightMode{{"type", "string"}, {"enum", {"off", "pocket", "searchlight", "flood"}}};
    add("game_enter_surface",
        "Land in 3D surface mode at the selected Voronoi site, specified direction/coordinates, or camera center.",
        {{"direction", position},
         {"latitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
         {"longitudeDegrees", number},
         {"flying", boolean},
         {"altitudeMeters", {{"type", "number"}, {"minimum", 0}}},
         {"yawRadians", number},
         {"pitchRadians", number},
         {"voxelGrid", boolean},
         {"flashlightMode", flashlightMode}},
        true);
    add("game_leave_surface", "Return from 3D surface mode cleanly to the orbital globe.");
    add("game_move_surface", "Move, fly, walk, jump, look, toggle 2:1 surface map, or teleport in 3D surface mode.",
        {{"forward", unitAxis},
         {"lateral", unitAxis},
         {"vertical", unitAxis},
         {"accelerated", boolean},
         {"jump", boolean},
         {"durationSeconds", {{"type", "number"}, {"minimum", 0}}},
         {"flying", boolean},
         {"cruiseMetersPerSecond", {{"type", "number"}, {"minimum", 1}, {"maximum", 2000}}},
         {"yawRadians", number},
         {"pitchRadians", number},
         {"deltaYawRadians", number},
         {"deltaPitchRadians", number},
         {"teleportDirection", position},
         {"teleportLatitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
         {"teleportLongitudeDegrees", number},
         {"flatMap", boolean},
         {"voxelGrid", boolean},
         {"flashlightMode", flashlightMode},
         {"liveTimePlaying", boolean},
         {"liveTimeStepSeconds", {{"type", "number"}, {"exclusiveMinimum", 0}, {"maximum", 120}}},
         {"watchUpcomingBolide", boolean}},
        true);

    return {{"tools", std::move(tools)}};
}

} // namespace

const nlohmann::json& listMcpTools() {
    static const auto tools = definitions();
    return tools;
}

} // namespace derivean::application
