// Cohesive MCP handler for sandbox_move_surface (270 lines): validates allowed keys and applies explorer motion,
// pose, lighting, weather preset, eclipse mode, HDR display preference, and drawer controls atomically.
#include "device/fn/DisplayOutputMetadata.hpp"
#include "interface/schema/SandboxDrawerTab.hpp"
#include "mcp/fn/DescribeSandboxMcpState.hpp"
#include "mcp/fn/SandboxMcpArgumentParsing.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "scene/schema/SandboxEclipseMode.hpp"
#include "scene/schema/SandboxLightingPreset.hpp"
#include "scene/schema/SandboxWeatherPreset.hpp"

#include <nlohmann/json.hpp>
#include <set>
#include <string>
#include <string_view>

namespace derivean::sandbox::detail {

nlohmann::json handleSandboxMoveSurfaceMcp(const nlohmann::json& arguments, const SandboxMcpTools& tools) {
    static const std::set<std::string_view> allowedKeys{
        "forward",
        "lateral",
        "vertical",
        "accelerated",
        "jump",
        "durationSeconds",
        "flying",
        "altitudeMeters",
        "cruiseMetersPerSecond",
        "yawRadians",
        "pitchRadians",
        "deltaYawRadians",
        "deltaPitchRadians",
        "teleportLatitudeDegrees",
        "teleportLongitudeDegrees",
        "lightingPreset",
        "weatherPreset",
        "volumetricFogDensityMultiplier",
        "eclipseMode",
        "flashlightMode",
        "clayGeometryMode",
        "highDynamicRangePreference",
        "drawerTab",
        "liveTimePlaying",
        "liveTimeStepSeconds",
        "sidebarVisible",
    };
    std::string errorMessage;
    if (!validateSandboxAllowedKeys(arguments, allowedKeys, errorMessage)) {
        return makeSandboxToolError(errorMessage);
    }
    if (arguments.empty()) {
        return makeSandboxToolError("Specify at least one parameter for sandbox_move_surface.");
    }

    constexpr double maximumSandboxMotionDurationSeconds = 60.0;
    const auto durationSeconds = readSandboxFiniteNumber(arguments, "durationSeconds", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }
    if (durationSeconds && (*durationSeconds < 0.0 || *durationSeconds > maximumSandboxMotionDurationSeconds)) {
        return makeSandboxToolError("durationSeconds must be in [0, 60].");
    }

    const bool hasLatitude = arguments.contains("teleportLatitudeDegrees");
    const bool hasLongitude = arguments.contains("teleportLongitudeDegrees");
    if (hasLatitude != hasLongitude) {
        return makeSandboxToolError("Specify both teleportLatitudeDegrees and teleportLongitudeDegrees together.");
    }
    const auto altitudeMeters = readSandboxFiniteNumber(arguments, "altitudeMeters", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }
    if (hasLatitude && hasLongitude) {
        const auto latitude = readSandboxFiniteNumber(arguments, "teleportLatitudeDegrees", errorMessage);
        const auto longitude = readSandboxFiniteNumber(arguments, "teleportLongitudeDegrees", errorMessage);
        if (!errorMessage.empty()) {
            return makeSandboxToolError(errorMessage);
        }
        if (auto outcome = tools.world.teleportGeographic(*latitude, *longitude, altitudeMeters); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    } else if (altitudeMeters) {
        if (auto outcome = tools.world.setAltitudeMeters(*altitudeMeters); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }

    if (const auto flying = readSandboxBoolean(arguments, "flying", errorMessage); !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (flying) {
        if (auto outcome = tools.world.setFlying(*flying); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto speed = readSandboxFiniteNumber(arguments, "cruiseMetersPerSecond", errorMessage);
        !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (speed) {
        if (auto outcome = tools.world.setCruiseSpeed(*speed); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }

    const auto yaw = readSandboxFiniteNumber(arguments, "yawRadians", errorMessage);
    const auto pitch = readSandboxFiniteNumber(arguments, "pitchRadians", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }
    if (yaw || pitch) {
        const auto& current = tools.world.explorer();
        if (auto outcome =
                tools.world.setOrientation(yaw.value_or(current.yawRadians), pitch.value_or(current.pitchRadians));
            !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }

    const auto deltaYaw = readSandboxFiniteNumber(arguments, "deltaYawRadians", errorMessage);
    const auto deltaPitch = readSandboxFiniteNumber(arguments, "deltaPitchRadians", errorMessage);
    if (!errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    }
    if (deltaYaw || deltaPitch) {
        if (auto outcome = tools.world.turn(deltaYaw.value_or(0.0), deltaPitch.value_or(0.0)); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }

    if (arguments.contains("lightingPreset")) {
        if (!arguments.at("lightingPreset").is_string()) {
            return makeSandboxToolError("lightingPreset must be a string.");
        }
        const auto parsed = parseSandboxLightingPreset(arguments.at("lightingPreset").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown lightingPreset; expected morning, noon, golden, twilight, or night.");
        }
        if (auto outcome = tools.world.setLightingPreset(*parsed); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (arguments.contains("weatherPreset")) {
        if (!arguments.at("weatherPreset").is_string()) {
            return makeSandboxToolError("weatherPreset must be a string.");
        }
        const auto parsed = parseSandboxWeatherPreset(arguments.at("weatherPreset").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown weatherPreset; expected clear, cumulus-high, alpine-low, d6-overcast, "
                                        "cirrus, multi-layer-combo, or terrain-bounce.");
        }
        if (auto outcome = tools.world.setWeatherPreset(*parsed); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto fogMultiplier = readSandboxFiniteNumber(arguments, "volumetricFogDensityMultiplier", errorMessage);
        !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (fogMultiplier) {
        if (auto outcome = tools.world.setVolumetricFogDensityMultiplier(static_cast<float>(*fogMultiplier));
            !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (arguments.contains("eclipseMode")) {
        if (!arguments.at("eclipseMode").is_string()) {
            return makeSandboxToolError("eclipseMode must be a string.");
        }
        const auto parsed = parseSandboxEclipseMode(arguments.at("eclipseMode").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown eclipseMode.");
        }
        if (auto outcome = tools.world.setEclipseMode(*parsed); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (arguments.contains("highDynamicRangePreference")) {
        if (!arguments.at("highDynamicRangePreference").is_string()) {
            return makeSandboxToolError("highDynamicRangePreference must be a string.");
        }
        const auto parsed = render::device::parseHighDynamicRangePreference(
            arguments.at("highDynamicRangePreference").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown highDynamicRangePreference; expected auto or off.");
        }
        if (tools.setHighDynamicRangePreference) {
            tools.setHighDynamicRangePreference(*parsed);
        }
    }
    if (arguments.contains("drawerTab")) {
        if (!arguments.at("drawerTab").is_string()) {
            return makeSandboxToolError("drawerTab must be a string.");
        }
        const auto parsed = parseSandboxDrawerTab(arguments.at("drawerTab").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown drawerTab; expected islands or checklist.");
        }
        if (tools.setActiveDrawerTab) {
            tools.setActiveDrawerTab(*parsed);
        }
    }
    if (arguments.contains("flashlightMode")) {
        if (!arguments.at("flashlightMode").is_string()) {
            return makeSandboxToolError("flashlightMode must be a string.");
        }
        const auto parsed =
            render::world::parseSurfaceFlashlightMode(arguments.at("flashlightMode").get_ref<const std::string&>());
        if (!parsed) {
            return makeSandboxToolError("Unknown flashlightMode; expected off, pocket, searchlight, or flood.");
        }
        if (auto outcome = tools.world.setFlashlightMode(*parsed); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto clayGeometryMode = readSandboxBoolean(arguments, "clayGeometryMode", errorMessage);
        !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (clayGeometryMode) {
        if (auto outcome = tools.world.setClayGeometryMode(*clayGeometryMode); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto playing = readSandboxBoolean(arguments, "liveTimePlaying", errorMessage); !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (playing) {
        if (auto outcome = tools.world.setLiveTimePlaying(*playing); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto stepSeconds = readSandboxFiniteNumber(arguments, "liveTimeStepSeconds", errorMessage);
        !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (stepSeconds) {
        if (*stepSeconds <= 0.0 || *stepSeconds > 86'400.0) {
            return makeSandboxToolError("liveTimeStepSeconds must be in (0, 86400].");
        }
        if (auto outcome = tools.world.advanceSolarTimeSeconds(*stepSeconds); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }
    if (const auto sidebarVisible = readSandboxBoolean(arguments, "sidebarVisible", errorMessage);
        !errorMessage.empty()) {
        return makeSandboxToolError(errorMessage);
    } else if (sidebarVisible && tools.setSidebarVisible) {
        tools.setSidebarVisible(*sidebarVisible);
    }

    if (durationSeconds && *durationSeconds > 0.0) {
        const auto forward = readSandboxFiniteNumber(arguments, "forward", errorMessage);
        const auto lateral = readSandboxFiniteNumber(arguments, "lateral", errorMessage);
        const auto vertical = readSandboxFiniteNumber(arguments, "vertical", errorMessage);
        const auto accelerated = readSandboxBoolean(arguments, "accelerated", errorMessage);
        const auto jump = readSandboxBoolean(arguments, "jump", errorMessage);
        if (!errorMessage.empty()) {
            return makeSandboxToolError(errorMessage);
        }
        engine::surfaceExplorer::SurfaceMotion motion{};
        motion.forward = forward.value_or(0.0);
        motion.lateral = lateral.value_or(0.0);
        motion.vertical = vertical.value_or(0.0);
        motion.accelerated = accelerated.value_or(false);
        motion.jump = jump.value_or(false);
        if (auto outcome = tools.world.stepMotion(motion, *durationSeconds); !outcome) {
            return makeSandboxToolError(outcome.error());
        }
    }

    return makeSandboxToolSuccess(describeSandboxState(tools));
}

} // namespace derivean::sandbox::detail
