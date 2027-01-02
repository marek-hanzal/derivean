#include "mcp/fn/ListSandboxMcpTools.hpp"

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"

#include <nlohmann/json.hpp>
#include <utility>

namespace derivean::sandbox {
namespace {

nlohmann::json buildSandboxToolDefinitions() {
    using nlohmann::json;

    json sceneIdentifiers = json::array();
    for (const auto& descriptor : sandboxSceneCatalog) {
        sceneIdentifiers.push_back(descriptor.identifier);
    }
    json checklistIdentifiers = json::array();
    for (const auto& descriptor : sandboxChecklistCatalog) {
        checklistIdentifiers.push_back(descriptor.identifier);
    }

    const json lightingEnum{{"type", "string"}, {"enum", {"morning", "noon", "golden", "twilight", "night"}}};
    const json weatherEnum{
        {"type", "string"},
        {"enum",
         {"clear", "cumulus-high", "alpine-low", "d6-overcast", "cirrus", "multi-layer-combo", "terrain-bounce"}},
    };
    const json eclipseEnum{
        {"type", "string"},
        {"enum", {"none", "solar-totality", "solar-diamond-ring", "lunar-blood-moon"}},
    };
    const json flashlightEnum{{"type", "string"}, {"enum", {"off", "pocket", "searchlight", "flood"}}};
    const json highDynamicRangeEnum{{"type", "string"}, {"enum", {"auto", "off"}}};
    const json drawerTabEnum{{"type", "string"}, {"enum", {"islands", "checklist"}}};
    const json checklistStatusEnum{{"type", "string"}, {"enum", {"pending", "ok", "bug"}}};
    const json axisNumber{{"type", "number"}, {"minimum", -1}, {"maximum", 1}};

    json toolList = json::array();
    const auto registerTool = [&](std::string_view toolName, std::string_view description,
                                  json propertyMap = json::object(), json requiredFields = json::array()) {
        json schema{
            {"type", "object"},
            {"additionalProperties", false},
            {"properties", std::move(propertyMap)},
        };
        if (!requiredFields.empty()) {
            schema["required"] = std::move(requiredFields);
        }
        toolList.push_back(json{
            {"name", toolName},
            {"description", description},
            {"inputSchema", std::move(schema)},
        });
    };

    registerTool("sandbox_get_state",
                 "Read active 3D Sandbox showcase island, Checklist status, explorer pose, solar lighting, weather, "
                 "HDR display mode, and render metrics.");
    registerTool("sandbox_list_scenes",
                 "List all deterministic 3D Sandbox showcase islands with coordinates and default poses.");
    registerTool("sandbox_list_checklist",
                 "List all deduplicated 1-click visual QA Checklist composite scenes, watch hints, variants, and "
                 "progress counts.");
    registerTool("sandbox_select_checklist_item",
                 "Activate a deterministic QA Checklist composite preset (optional variant) on real planetary columns "
                 "in one call.",
                 json{
                     {"item", {{"type", "string"}, {"enum", checklistIdentifiers}}},
                     {"variant", {{"type", "string"}}},
                     {"openChecklistTab", {{"type", "boolean"}, {"default", true}}},
                 },
                 json::array({"item"}));
    registerTool("sandbox_set_checklist_status",
                 "Mark a QA Checklist item pending, ok, or bug (bug captures a screenshot under .out/sandbox/checklist "
                 "and builds a repro report).",
                 json{
                     {"item", {{"type", "string"}, {"enum", std::move(checklistIdentifiers)}}},
                     {"status", checklistStatusEnum},
                     {"captureOnBug", {{"type", "boolean"}, {"default", true}}},
                 },
                 json::array({"item", "status"}));
    registerTool("sandbox_select_scene",
                 "Teleport immediately to a showcase island with optional lighting preset and camera pose overrides.",
                 json{
                     {"scene", {{"type", "string"}, {"enum", std::move(sceneIdentifiers)}}},
                     {"lightingPreset", lightingEnum},
                     {"weatherPreset", weatherEnum},
                     {"flying", {{"type", "boolean"}}},
                     {"altitudeMeters", {{"type", "number"}, {"minimum", 0}}},
                     {"yawRadians", {{"type", "number"}}},
                     {"pitchRadians", {{"type", "number"}}},
                     {"clayGeometryMode", {{"type", "boolean"}}},
                 },
                 json::array({"scene"}));
    registerTool("sandbox_move_surface",
                 "Move, walk, fly, turn, teleport, or adjust solar lighting, weather, eclipse, HDR, and explorer "
                 "controls in 3D Sandbox mode.",
                 json{
                     {"forward", axisNumber},
                     {"lateral", axisNumber},
                     {"vertical", axisNumber},
                     {"accelerated", {{"type", "boolean"}}},
                     {"jump", {{"type", "boolean"}}},
                     {"durationSeconds", {{"type", "number"}, {"minimum", 0}, {"maximum", 60}}},
                     {"flying", {{"type", "boolean"}}},
                     {"altitudeMeters", {{"type", "number"}, {"minimum", 0}}},
                     {"cruiseMetersPerSecond",
                      {{"type", "number"},
                       {"minimum", engine::surfaceExplorer::minimumFlightMetersPerSecond},
                       {"maximum", engine::surfaceExplorer::maximumCruiseMetersPerSecond}}},
                     {"yawRadians", {{"type", "number"}}},
                     {"pitchRadians", {{"type", "number"}}},
                     {"deltaYawRadians", {{"type", "number"}}},
                     {"deltaPitchRadians", {{"type", "number"}}},
                     {"teleportLatitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
                     {"teleportLongitudeDegrees", {{"type", "number"}}},
                     {"lightingPreset", lightingEnum},
                     {"weatherPreset", weatherEnum},
                     {"volumetricFogDensityMultiplier", {{"type", "number"}, {"minimum", 0}, {"maximum", 4}}},
                     {"eclipseMode", eclipseEnum},
                     {"flashlightMode", flashlightEnum},
                     {"clayGeometryMode", {{"type", "boolean"}}},
                     {"highDynamicRangePreference", highDynamicRangeEnum},
                     {"drawerTab", drawerTabEnum},
                     {"liveTimePlaying", {{"type", "boolean"}}},
                     {"liveTimeStepSeconds", {{"type", "number"}, {"exclusiveMinimum", 0}, {"maximum", 86400}}},
                     {"sidebarVisible", {{"type", "boolean"}}},
                 });
    registerTool(
        "sandbox_screenshot",
        "Render a converged 3D Sandbox frame to PNG and return its local path, dimensions, pixel metrics, and state.",
        json{
            {"hideUserInterface", {{"type", "boolean"}, {"default", false}}},
        });
    registerTool(
        "game_inspect_surface_point",
        "Read-only 3D surface raycast and full 4-section provenance inspection (location/mesh/LOD, GPU Meso tile & "
        "operators, archetypes/fields/SurfaceAnchorSlot, 28-row material/chemistry, and @catalog/@sandbox isolation "
        "keys). Defaults to center crosshair (0.5, 0.5) when no coordinates are provided.",
        json{
            {"screenNormalizedX", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}},
            {"screenNormalizedY", {{"type", "number"}, {"minimum", 0}, {"maximum", 1}}},
            {"latitudeDegrees", {{"type", "number"}, {"minimum", -90}, {"maximum", 90}}},
            {"longitudeDegrees", {{"type", "number"}}},
            {"maximumDistanceMeters",
             {{"type", "number"},
              {"exclusiveMinimum", 0},
              {"maximum", engine::surfaceInspection::absoluteSurfaceInspectionMaximumDistanceMeters},
              {"default", engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters}}},
            {"showOverlay", {{"type", "boolean"}}},
        });

    return {{"tools", std::move(toolList)}};
}

} // namespace

const nlohmann::json& listSandboxMcpTools() {
    static const nlohmann::json cachedTools = buildSandboxToolDefinitions();
    return cachedTools;
}

} // namespace derivean::sandbox
