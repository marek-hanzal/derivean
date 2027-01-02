#include "mcp/fn/SurfaceMcpTools.hpp"

#include "geography/fn/GeographicCoordinates.hpp"
#include "live-surface-time/fn/DayNightTimeScaleOperations.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/ParseSurfaceInspectionMcpArguments.hpp"

#include "planet/service/PlanetControl.hpp"
#include <cmath>
#include <nlohmann/json.hpp>
#include <optional>
#include <string>
#include <utility>

namespace derivean::application {
namespace {

[[nodiscard]] std::expected<std::optional<core::Vector3Double>, std::string> parseOptionalDirection(
    const nlohmann::json& arguments, const char* vectorKey, const char* latitudeKey, const char* longitudeKey) {
    const bool hasVector = arguments.contains(vectorKey);
    const bool hasLatitude = arguments.contains(latitudeKey);
    const bool hasLongitude = arguments.contains(longitudeKey);
    if (hasVector && (hasLatitude || hasLongitude)) {
        return std::unexpected("Specify either a 3D direction vector or latitude/longitude degrees, not both.");
    }
    if (hasLatitude != hasLongitude) {
        return std::unexpected("Specify both latitudeDegrees and longitudeDegrees together.");
    }
    if (hasVector) {
        const auto& vector = arguments.at(vectorKey);
        const core::Vector3Double direction{vector[0].get<double>(), vector[1].get<double>(), vector[2].get<double>()};
        if (!std::isfinite(direction.coordinateX) || !std::isfinite(direction.coordinateY) ||
            !std::isfinite(direction.coordinateZ)) {
            return std::unexpected("Direction vector must be finite.");
        }
        return direction;
    }
    if (hasLatitude && hasLongitude) {
        const double latitude = arguments.at(latitudeKey).get<double>();
        const double longitude = arguments.at(longitudeKey).get<double>();
        if (!std::isfinite(latitude) || !std::isfinite(longitude) || latitude < -90.0 || latitude > 90.0) {
            return std::unexpected("Latitude must be in [-90, 90] and longitude must be finite.");
        }
        const auto unit = simulation::sphere::computeDirectionFromGeographicDegrees(latitude, longitude);
        return core::Vector3Double{unit.coordinateX, unit.coordinateY, unit.coordinateZ};
    }
    return std::optional<core::Vector3Double>{};
}

[[nodiscard]] PlanetControl::Result applyOptionalFlashlightMode(PlanetControl& planet,
                                                                const nlohmann::json& arguments) {
    if (!arguments.contains("flashlightMode")) {
        return {};
    }
    const auto parsed = render::world::parseSurfaceFlashlightMode(arguments.at("flashlightMode").get<std::string>());
    if (!parsed) {
        return std::unexpected("Unknown flashlightMode; expected off, pocket, searchlight, or flood.");
    }
    return planet.setSurfaceFlashlightMode(*parsed);
}

[[nodiscard]] PlanetControl::Result applyOptionalDayNightTimeScalePreset(PlanetControl& planet,
                                                                         const nlohmann::json& arguments) {
    if (!arguments.contains("dayNightTimeScalePreset")) {
        return {};
    }
    const auto parsed = engine::liveSurfaceTime::parseDayNightTimeScalePreset(
        arguments.at("dayNightTimeScalePreset").get<std::string>());
    if (!parsed) {
        return std::unexpected("Unknown dayNightTimeScalePreset; expected paused, 1x, 30x, 120x, or 600x.");
    }
    return planet.setSurfaceDayNightTimeScalePreset(*parsed);
}

} // namespace

PlanetControl::Result handleEnterSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments) {
    auto direction = parseOptionalDirection(arguments, "direction", "latitudeDegrees", "longitudeDegrees");
    if (!direction) {
        return std::unexpected(std::move(direction.error()));
    }
    const bool flying = arguments.value("flying", false);
    const double altitudeMeters = arguments.value("altitudeMeters", 0.0);
    std::optional<double> yawRadians;
    std::optional<double> pitchRadians;
    if (arguments.contains("yawRadians")) {
        yawRadians = arguments.at("yawRadians").get<double>();
    }
    if (arguments.contains("pitchRadians")) {
        pitchRadians = arguments.at("pitchRadians").get<double>();
    }
    auto entered = planet.enterLocalSurface(*direction, flying, altitudeMeters, yawRadians, pitchRadians);
    if (!entered) {
        return entered;
    }
    if (auto flashlightResult = applyOptionalFlashlightMode(planet, arguments); !flashlightResult) {
        return flashlightResult;
    }
    if (auto timeScaleResult = applyOptionalDayNightTimeScalePreset(planet, arguments); !timeScaleResult) {
        return timeScaleResult;
    }
    if (arguments.contains("temporalAntialiasingEnabled")) {
        return planet.setSurfaceTemporalAntialiasingEnabled(arguments.at("temporalAntialiasingEnabled").get<bool>());
    }
    return {};
}

PlanetControl::Result handleMoveSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments) {
    if (!planet.surfaceActive()) {
        return std::unexpected("Not in 3D surface mode. Call game_enter_surface first.");
    }
    if (arguments.empty()) {
        return std::unexpected("Specify at least one surface motion or state parameter.");
    }

    constexpr double maximumSurfaceMotionDurationSeconds = 60.0;
    const double durationSeconds = arguments.value("durationSeconds", 0.0);
    if (!std::isfinite(durationSeconds) || durationSeconds < 0.0 ||
        durationSeconds > maximumSurfaceMotionDurationSeconds) {
        return std::unexpected("durationSeconds must be finite and in [0, 60].");
    }

    auto teleport =
        parseOptionalDirection(arguments, "teleportDirection", "teleportLatitudeDegrees", "teleportLongitudeDegrees");
    if (!teleport) {
        return std::unexpected(std::move(teleport.error()));
    }
    if (*teleport) {
        if (auto relocated = planet.teleportSurface(**teleport); !relocated) {
            return relocated;
        }
    }
    if (arguments.contains("flying")) {
        if (auto result = planet.setSurfaceFlying(arguments.at("flying").get<bool>()); !result) {
            return result;
        }
    }
    if (arguments.contains("cruiseMetersPerSecond")) {
        if (auto result = planet.setSurfaceCruiseSpeed(arguments.at("cruiseMetersPerSecond").get<double>()); !result) {
            return result;
        }
    }
    if (arguments.contains("yawRadians") || arguments.contains("pitchRadians")) {
        const auto& current = planet.surfaceState().explorer;
        const double yaw = arguments.value("yawRadians", current.yawRadians);
        const double pitch = arguments.value("pitchRadians", current.pitchRadians);
        if (auto result = planet.setSurfaceOrientation(yaw, pitch); !result) {
            return result;
        }
    }
    if (arguments.contains("deltaYawRadians") || arguments.contains("deltaPitchRadians")) {
        const double deltaYaw = arguments.value("deltaYawRadians", 0.0);
        const double deltaPitch = arguments.value("deltaPitchRadians", 0.0);
        if (auto result = planet.turnSurface(deltaYaw, deltaPitch); !result) {
            return result;
        }
    }
    if (auto result = applyOptionalFlashlightMode(planet, arguments); !result) {
        return result;
    }
    if (arguments.contains("temporalAntialiasingEnabled")) {
        if (auto result =
                planet.setSurfaceTemporalAntialiasingEnabled(arguments.at("temporalAntialiasingEnabled").get<bool>());
            !result) {
            return result;
        }
    }
    if (arguments.contains("flatMap")) {
        if (auto result = planet.setSurfaceFlatMap(arguments.at("flatMap").get<bool>()); !result) {
            return result;
        }
    }
    if (auto result = applyOptionalDayNightTimeScalePreset(planet, arguments); !result) {
        return result;
    }
    if (arguments.contains("liveTimePlaying")) {
        if (auto result = planet.setSurfaceLiveTimePlaying(arguments.at("liveTimePlaying").get<bool>()); !result) {
            return result;
        }
    }
    if (arguments.value("watchUpcomingBolide", false)) {
        if (auto result = planet.watchNextUpcomingBolide(); !result) {
            return result;
        }
    }
    if (arguments.contains("liveTimeStepSeconds")) {
        const double stepSeconds = arguments.at("liveTimeStepSeconds").get<double>();
        if (auto result = planet.stepSurfaceLiveTime(stepSeconds); !result) {
            return result;
        }
    }
    if (arguments.contains("liveWallClockStepSeconds")) {
        const double wallClockStepSeconds = arguments.at("liveWallClockStepSeconds").get<double>();
        if (auto result = planet.stepSurfaceWallClockLiveTime(wallClockStepSeconds); !result) {
            return result;
        }
    }

    if (durationSeconds > 0.0) {
        engine::surfaceExplorer::SurfaceMotion motion{};
        motion.forward = arguments.value("forward", 0.0);
        motion.lateral = arguments.value("lateral", 0.0);
        motion.vertical = arguments.value("vertical", 0.0);
        motion.accelerated = arguments.value("accelerated", false);
        motion.jump = arguments.value("jump", false);
        if (auto stepped = planet.stepSurfaceMotion(motion, durationSeconds); !stepped) {
            return stepped;
        }
    }
    return {};
}

std::expected<nlohmann::json, std::string> handleInspectSurfacePointMcp(PlanetControl& planet,
                                                                        const nlohmann::json& arguments) {
    auto request = engine::surfaceInspection::parseSurfaceInspectionMcpArguments(arguments);
    if (!request) {
        return std::unexpected(std::move(request.error()));
    }
    auto report = request->geographicMode
                      ? planet.inspectSurfaceGeographicPoint(request->firstCoordinate, request->secondCoordinate,
                                                             request->maximumDistanceMeters, request->showOverlay)
                      : planet.inspectSurfaceScreenPoint(request->firstCoordinate, request->secondCoordinate,
                                                         request->maximumDistanceMeters, request->showOverlay);
    if (!report) {
        return std::unexpected(std::move(report.error()));
    }
    nlohmann::json payload =
        nlohmann::json::parse(engine::surfaceInspection::formatSurfacePointInspectionJson(*report));
    payload["overlayVisible"] = planet.surfaceInspectorVisible();
    return payload;
}

} // namespace derivean::application
