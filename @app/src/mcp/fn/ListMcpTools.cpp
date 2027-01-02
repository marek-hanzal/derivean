#include "mcp/fn/ListMcpTools.hpp"

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "live-surface-time/constant/DayNightTimeScaleConstants.hpp"
#include "planet-run/constant/InitialPointCount.hpp"
#include "planet/constant/PlanetLayers.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"

#include <nlohmann/json.hpp>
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
    const json archivePath{
        {"type", "string"},
        {"minLength", 1},
        {"description", "Explicit filesystem path to a portable '.drvplanet' archive file."},
    };
    add("game_save_planet",
        "Save the committed planet as an immutable zstd '.drvplanet' archive (with periodic Deep-Time checkpoints) "
        "plus a separate '.drvsession' player state file.",
        {{"slot", slot}, {"path", archivePath}}, true);
    add("game_load_planet",
        "Load a committed planet checkpoint from a portable zstd '.drvplanet' archive using O(1) random seek and "
        "restore matching player session state.",
        {{"slot", slot}, {"path", archivePath}, {"checkpointStep", integer}}, true);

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
        {"longitudeRadians",
         {{"type", "number"},
          {"description", "3D orbital camera azimuth radians (+Z = +90 deg; -geographic longitude)"}}},
        {"latitudeRadians", number},
        {"zoom", {{"type", "number"}, {"exclusiveMinimum", 0}, {"maximum", engine::camera::maximumOrbitalZoom}}},
        {"flatMap", boolean},
        {"flatZoom",
         {{"type", "number"},
          {"minimum", 1},
          {"maximum", static_cast<double>(engine::camera::maximumOrbitalFlatZoom)}}},
        {"flatCenterLongitudeRadians",
         {{"type", "number"}, {"description", "2:1 flat map center East-positive geographic longitude radians"}}},
        {"flatCenterLatitudeRadians", number},
        {"showGrid", boolean},
        {"showContours", boolean},
        {"daylight", boolean},
        {"layer", layer},
        {"vectorOverlay", vectorOverlay},
        {"depthMeters", {{"type", "number"}, {"minimum", 0}}},
        {"inspectorVisible", boolean},
        {"performanceOverlayVisible", boolean},
        {"clayGeometryMode", boolean},
        {"temporalResolutionMode", {{"type", "string"}, {"enum", {"native", "fixed", "auto60", "auto120"}}}},
        {"temporalFixedRenderScale",
         {{"type", "number"},
          {"minimum", static_cast<double>(render::temporalSuperResolution::minimumTemporalRenderScale)},
          {"maximum", static_cast<double>(render::temporalSuperResolution::maximumTemporalRenderScale)}}},
        {"framePacingPolicy", {{"type", "string"}, {"enum", {"adaptive", "cap60", "cap120", "quietLaptop"}}}},
        {"quietLaptopMode", {{"type", "string"}, {"enum", {"auto", "on", "off"}}}},
        {"hdrDisplayOutput", {{"type", "string"}, {"enum", {"auto", "off"}}}},
        {"audioEnabled", boolean},
    };
    add("game_set_view",
        "Edit orbital camera, 2:1 flat map framing, Voronoi grid, topographic contours, diagnostic layer, vector arrow "
        "overlay, or inspected site.",
        std::move(viewProperties), true);

    const json unitAxis{{"type", "number"}, {"minimum", -1}, {"maximum", 1}};
    const json flashlightMode{{"type", "string"}, {"enum", {"off", "pocket", "searchlight", "flood"}}};
    json dayNightTimeScalePresets = json::array();
    for (const auto& descriptor : engine::liveSurfaceTime::dayNightTimeScaleDescriptors) {
        dayNightTimeScalePresets.push_back(descriptor.identifier);
    }
    const json dayNightTimeScalePreset{{"type", "string"}, {"enum", std::move(dayNightTimeScalePresets)}};
    add("game_enter_surface",
        "Land in 3D surface mode at the selected Voronoi site, specified direction/coordinates, or camera center. "
        "Available on Deep Time planets once generation completes at 4.568 Gyr.",
        {{"direction", position},
         {"latitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
         {"longitudeDegrees", number},
         {"flying", boolean},
         {"altitudeMeters", {{"type", "number"}, {"minimum", 0}}},
         {"yawRadians", number},
         {"pitchRadians", number},
         {"flashlightMode", flashlightMode},
         {"dayNightTimeScalePreset", dayNightTimeScalePreset}},
        true);
    add("game_leave_surface", "Return from 3D surface mode cleanly to the orbital globe.");
    add("game_move_surface", "Move, fly, walk, jump, look, toggle 2:1 surface map, or teleport in 3D surface mode.",
        {{"forward", unitAxis},
         {"lateral", unitAxis},
         {"vertical", unitAxis},
         {"accelerated", boolean},
         {"jump", boolean},
         {"durationSeconds", {{"type", "number"}, {"minimum", 0}, {"maximum", 60}}},
         {"flying", boolean},
         {"cruiseMetersPerSecond",
          {{"type", "number"},
           {"minimum", engine::surfaceExplorer::minimumFlightMetersPerSecond},
           {"maximum", engine::surfaceExplorer::maximumCruiseMetersPerSecond}}},
         {"yawRadians", number},
         {"pitchRadians", number},
         {"deltaYawRadians", number},
         {"deltaPitchRadians", number},
         {"teleportDirection", position},
         {"teleportLatitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
         {"teleportLongitudeDegrees", number},
         {"flatMap", boolean},
         {"flashlightMode", flashlightMode},
         {"liveTimePlaying", boolean},
         {"dayNightTimeScalePreset", dayNightTimeScalePreset},
         {"liveTimeStepSeconds", {{"type", "number"}, {"exclusiveMinimum", 0}, {"maximum", 120}}},
         {"liveWallClockStepSeconds", {{"type", "number"}, {"exclusiveMinimum", 0}, {"maximum", 120}}},
         {"watchUpcomingBolide", boolean}},
        true);
    add("game_inspect_surface_point",
        "Read-only 3D surface raycast and full 4-section provenance inspection (location/mesh/LOD, GPU Meso tile & "
        "operators, archetypes/fields/SurfaceAnchorSlot, 28-row material/chemistry, and @catalog/@sandbox isolation "
        "keys). Defaults to center crosshair (0.5, 0.5) when no coordinates are provided.",
        {{"screenNormalizedX", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}},
         {"screenNormalizedY", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}},
         {"latitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
         {"longitudeDegrees", number},
         {"maximumDistanceMeters",
          {{"type", "number"},
           {"exclusiveMinimum", 0},
           {"maximum", engine::surfaceInspection::absoluteSurfaceInspectionMaximumDistanceMeters},
           {"default", engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters}}},
         {"showOverlay", boolean}},
        true);

    return {{"tools", std::move(tools)}};
}

} // namespace

const nlohmann::json& listMcpTools() {
    static const auto tools = definitions();
    return tools;
}

} // namespace derivean::application
