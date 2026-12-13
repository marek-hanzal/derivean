#include "surface-control-mcp/fn/ControlPlayerMcp.hpp"

#include "planet-chronology/fn/PlanPlanetAdvance.hpp"
#include "planet-surface-input/fn/StepPlayer.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "surface-control-mcp/fn/SurfaceCommand.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <cmath>
#include <nlohmann/json.hpp>

namespace derivean::application {
namespace {

// Bound a single command to 1,024 normal live intervals. Shorter travel uses fractional axis input.
constexpr double minimumStepSeconds = 1.0 / 128.0;
constexpr double maximumStepSeconds = 8.0;

} // namespace

nlohmann::json playerControlProperties() {
    auto properties = surfaceCommandProperties();
    const auto axis = [](const char* description) {
        return nlohmann::json{
            {"type", "number"}, {"minimum", -1.0}, {"maximum", 1.0}, {"default", 0.0}, {"description", description}};
    };
    properties["forward"] = axis("Positive forward, negative backward. Flight follows camera pitch.");
    properties["lateral"] = axis("Positive right, negative left.");
    properties["vertical"] = axis("Flight only. Positive up, negative down along the local radius.");
    properties["flying"] = {{"type", "boolean"}, {"description", "Set flight mode. Omit to keep the current mode."}};
    properties["seconds"] = {
        {"type", "number"},
        {"default", 0.0},
        {"anyOf",
         nlohmann::json::array({{{"const", 0}}, {{"minimum", minimumStepSeconds}, {"maximum", maximumStepSeconds}}})},
        {"description", "One paused player and planet step. Zero only turns, switches flight or releases controls."}};
    return properties;
}

const char* controlPlayerMcp(PlanetSurfaceSessionState& session, const nlohmann::json& arguments) {
    using namespace engine::surfaceExplorer;
    if (!session.hasLanded || session.navigation.opened ||
        !simulation::chronology::isPlanetGenerationComplete(session.timeline.confirmedClock)) {
        return "Finish generation, land and enter the surface view first.";
    }
    if (const auto* error = checkSurfaceCommand(session, arguments)) {
        return error;
    }
    for (const auto& [key, value] : arguments.items()) {
        if (key == "worldRunIdentifier" || key == "snapshotRevision" || key == "yawDegrees" || key == "pitchDegrees") {
            continue;
        }
        if (key == "seconds" && value.is_number()) {
            const double seconds = value.get<double>();
            if (seconds == 0.0 || (seconds >= minimumStepSeconds && seconds <= maximumStepSeconds)) {
                continue;
            }
        } else if (key == "flying" && value.is_boolean()) {
            continue;
        } else if ((key == "forward" || key == "lateral" || key == "vertical") && value.is_number() &&
                   std::abs(value.get<double>()) <= 1.0) {
            continue;
        }
        return "Unknown player control or invalid value. See the ranges in tools/list.";
    }

    auto pose = session.explorer;
    const double radiusMeters = session.planetState.grid->planetRadiusMeters;
    const auto direction = surfaceExplorerDirection(pose, radiusMeters);
    aimSurfaceCamera(pose, radiusMeters, {direction.x, direction.y, direction.z}, arguments);
    const bool flying = arguments.value("flying", pose.flying);
    const SurfaceMotion motion{.forward = arguments.value("forward", 0.0),
                               .lateral = arguments.value("lateral", 0.0),
                               .vertical = arguments.value("vertical", 0.0)};
    if (!flying && motion.vertical != 0.0) {
        return "Vertical input requires flight.";
    }
    const double seconds = arguments.value("seconds", 0.0);
    if (seconds > 0.0) {
        return stepPlayer(session, {session.motion.confirmed, motion, pose.yawRadians, pose.pitchRadians, flying},
                          seconds);
    }
    if (motion.forward != 0.0 || motion.lateral != 0.0 || motion.vertical != 0.0) {
        return "Nonzero movement requires a positive duration in seconds.";
    }
    // With no time to integrate the camera and flight switch are the only pose changes.
    if (flying != pose.flying) {
        toggleSurfaceFlight(pose);
    }
    session.explorer = pose;
    session.motion.held = {};
    return nullptr;
}

} // namespace derivean::application
