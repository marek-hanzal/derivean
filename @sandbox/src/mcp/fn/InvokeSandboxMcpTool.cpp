#include "mcp/fn/InvokeSandboxMcpTool.hpp"

#include "mcp/fn/DescribeSandboxMcpState.hpp"
#include "mcp/fn/SandboxMcpArgumentParsing.hpp"
#include "scene/constant/SandboxSceneCatalog.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <nlohmann/json.hpp>
#include <optional>
#include <set>
#include <string>
#include <string_view>

namespace derivean::sandbox {
namespace {

using nlohmann::json;

json handleSelectScene(const json& arguments, const SandboxMcpTools& tools) {
    static const std::set<std::string_view> allowedKeys{
        "scene",          "lightingPreset", "weatherPreset", "flying",
        "altitudeMeters", "yawRadians",     "pitchRadians",  "clayGeometryMode",
    };
    std::string errorMessage;
    if (!detail::validateSandboxAllowedKeys(arguments, allowedKeys, errorMessage)) {
        return detail::makeSandboxToolError(errorMessage);
    }
    if (!arguments.contains("scene") || !arguments.at("scene").is_string()) {
        return detail::makeSandboxToolError("sandbox_select_scene requires a string 'scene' identifier.");
    }
    const auto sceneIndex = findSandboxSceneIndexByIdentifier(arguments.at("scene").get_ref<const std::string&>());
    if (!sceneIndex) {
        return detail::makeSandboxToolError(
            "Unknown sandbox scene identifier. Call sandbox_list_scenes for valid identifiers.");
    }

    std::optional<SandboxLightingPreset> lightingOverride;
    if (arguments.contains("lightingPreset")) {
        if (!arguments.at("lightingPreset").is_string()) {
            return detail::makeSandboxToolError("lightingPreset must be a string.");
        }
        lightingOverride = parseSandboxLightingPreset(arguments.at("lightingPreset").get_ref<const std::string&>());
        if (!lightingOverride) {
            return detail::makeSandboxToolError(
                "Unknown lightingPreset; expected morning, noon, golden, twilight, or night.");
        }
    }

    std::optional<SandboxWeatherPreset> weatherOverride;
    if (arguments.contains("weatherPreset")) {
        if (!arguments.at("weatherPreset").is_string()) {
            return detail::makeSandboxToolError("weatherPreset must be a string.");
        }
        weatherOverride = parseSandboxWeatherPreset(arguments.at("weatherPreset").get_ref<const std::string&>());
        if (!weatherOverride) {
            return detail::makeSandboxToolError("Unknown weatherPreset; expected clear, cumulus-high, alpine-low, "
                                                "d6-overcast, cirrus, multi-layer-combo, or terrain-bounce.");
        }
    }

    const auto flying = detail::readSandboxBoolean(arguments, "flying", errorMessage);
    if (!errorMessage.empty()) {
        return detail::makeSandboxToolError(errorMessage);
    }
    const auto altitudeMeters = detail::readSandboxFiniteNumber(arguments, "altitudeMeters", errorMessage);
    if (!errorMessage.empty()) {
        return detail::makeSandboxToolError(errorMessage);
    }
    const auto yawRadians = detail::readSandboxFiniteNumber(arguments, "yawRadians", errorMessage);
    if (!errorMessage.empty()) {
        return detail::makeSandboxToolError(errorMessage);
    }
    const auto pitchRadians = detail::readSandboxFiniteNumber(arguments, "pitchRadians", errorMessage);
    if (!errorMessage.empty()) {
        return detail::makeSandboxToolError(errorMessage);
    }
    const auto clayGeometryMode = detail::readSandboxBoolean(arguments, "clayGeometryMode", errorMessage);
    if (!errorMessage.empty()) {
        return detail::makeSandboxToolError(errorMessage);
    }

    auto outcome =
        tools.world.selectScene(*sceneIndex, lightingOverride, flying, altitudeMeters, yawRadians, pitchRadians);
    if (!outcome) {
        return detail::makeSandboxToolError(outcome.error());
    }
    if (weatherOverride) {
        if (auto weatherOutcome = tools.world.setWeatherPreset(*weatherOverride); !weatherOutcome) {
            return detail::makeSandboxToolError(weatherOutcome.error());
        }
    }
    if (clayGeometryMode) {
        if (auto clayOutcome = tools.world.setClayGeometryMode(*clayGeometryMode); !clayOutcome) {
            return detail::makeSandboxToolError(clayOutcome.error());
        }
    }
    if (tools.synchronizeDisplayPreference) {
        tools.synchronizeDisplayPreference();
    }
    return detail::makeSandboxToolSuccess(describeSandboxState(tools));
}

} // namespace

nlohmann::json invokeSandboxMcpTool(const nlohmann::json& parameters, const SandboxMcpTools& tools) {
    const std::string& toolName = parameters.at("name").get_ref<const std::string&>();
    const json arguments = parameters.value("arguments", json::object());
    std::string errorMessage;

    if (toolName == "sandbox_get_state") {
        if (!detail::validateSandboxAllowedKeys(arguments, {}, errorMessage)) {
            return detail::makeSandboxToolError(errorMessage);
        }
        return detail::makeSandboxToolSuccess(describeSandboxState(tools));
    }
    if (toolName == "sandbox_list_scenes") {
        if (!detail::validateSandboxAllowedKeys(arguments, {}, errorMessage)) {
            return detail::makeSandboxToolError(errorMessage);
        }
        return detail::makeSandboxToolSuccess(describeSandboxSceneList(tools.world));
    }
    if (toolName == "sandbox_list_checklist") {
        if (!detail::validateSandboxAllowedKeys(arguments, {}, errorMessage)) {
            return detail::makeSandboxToolError(errorMessage);
        }
        return detail::makeSandboxToolSuccess(describeSandboxChecklist(tools.world));
    }
    if (toolName == "sandbox_select_checklist_item") {
        return detail::handleSandboxSelectChecklistItemMcp(arguments, tools);
    }
    if (toolName == "sandbox_set_checklist_status") {
        return detail::handleSandboxSetChecklistStatusMcp(arguments, tools);
    }
    if (toolName == "sandbox_select_scene") {
        return handleSelectScene(arguments, tools);
    }
    if (toolName == "sandbox_move_surface") {
        return detail::handleSandboxMoveSurfaceMcp(arguments, tools);
    }
    if (toolName == "sandbox_screenshot") {
        if (!detail::validateSandboxAllowedKeys(arguments, {"hideUserInterface"}, errorMessage)) {
            return detail::makeSandboxToolError(errorMessage);
        }
        const auto hideUserInterface = detail::readSandboxBoolean(arguments, "hideUserInterface", errorMessage);
        if (!errorMessage.empty()) {
            return detail::makeSandboxToolError(errorMessage);
        }
        if (!tools.captureScreenshot) {
            return detail::makeSandboxToolError("Screenshot capture is unavailable.");
        }
        json captureResult = tools.captureScreenshot(hideUserInterface.value_or(false));
        if (captureResult.is_null()) {
            return detail::makeSandboxToolError("Could not capture Sandbox screenshot. Check GPU availability.");
        }
        return detail::makeSandboxToolSuccess(std::move(captureResult));
    }
    if (toolName == "game_inspect_surface_point") {
        static const std::set<std::string_view> allowedKeys{
            "screenNormalizedX", "screenNormalizedY",     "latitudeDegrees",
            "longitudeDegrees",  "maximumDistanceMeters", "showOverlay",
        };
        if (!detail::validateSandboxAllowedKeys(arguments, allowedKeys, errorMessage)) {
            return detail::makeSandboxToolError(errorMessage);
        }
        for (const char* numericKey : {"screenNormalizedX", "screenNormalizedY", "latitudeDegrees", "longitudeDegrees",
                                       "maximumDistanceMeters"}) {
            static_cast<void>(detail::readSandboxFiniteNumber(arguments, numericKey, errorMessage));
            if (!errorMessage.empty()) {
                return detail::makeSandboxToolError(errorMessage);
            }
        }
        static_cast<void>(detail::readSandboxBoolean(arguments, "showOverlay", errorMessage));
        if (!errorMessage.empty()) {
            return detail::makeSandboxToolError(errorMessage);
        }
        if (!tools.inspectSurfacePoint) {
            return detail::makeSandboxToolError("Surface inspection is unavailable.");
        }
        auto inspected = tools.inspectSurfacePoint(arguments);
        if (!inspected) {
            return detail::makeSandboxToolError(inspected.error());
        }
        return detail::makeSandboxToolSuccess(std::move(*inspected));
    }
    return nullptr;
}

} // namespace derivean::sandbox
