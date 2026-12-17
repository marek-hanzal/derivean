// Cohesive MCP surface entry, navigation, live-time, read-only fault forecast, and telemetry serializer (261 lines).
#include "mcp/fn/SurfaceMcpTools.hpp"

#include "astronomy/fn/MakeInitialOrbitConfiguration.hpp"
#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "astronomy/schema/PlanetSkyAstronomyState.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "lunar-observation/fn/ObserveMoon.hpp"
#include "planet-surface/fn/SurfaceFlashlightSettings.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <cmath>
#include <optional>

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
    if (arguments.contains("voxelGrid")) {
        if (auto grid = planet.setSurfaceVoxelGrid(arguments.at("voxelGrid").get<bool>()); !grid) {
            return grid;
        }
    }
    return applyOptionalFlashlightMode(planet, arguments);
}

PlanetControl::Result handleMoveSurfaceMcp(PlanetControl& planet, const nlohmann::json& arguments) {
    if (!planet.surfaceActive()) {
        return std::unexpected("Not in 3D surface mode. Call game_enter_surface first.");
    }
    if (arguments.empty()) {
        return std::unexpected("Specify at least one surface motion or state parameter.");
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
    if (arguments.contains("voxelGrid")) {
        if (auto result = planet.setSurfaceVoxelGrid(arguments.at("voxelGrid").get<bool>()); !result) {
            return result;
        }
    }
    if (auto result = applyOptionalFlashlightMode(planet, arguments); !result) {
        return result;
    }
    if (arguments.contains("flatMap")) {
        if (auto result = planet.setSurfaceFlatMap(arguments.at("flatMap").get<bool>()); !result) {
            return result;
        }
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

    const double durationSeconds = arguments.value("durationSeconds", 0.0);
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

nlohmann::json describeSurfaceStateMcp(const PlanetControl& planet,
                                       const std::shared_ptr<const engine::planetRun::Snapshot>& snapshot) {
    const auto& surface = planet.surfaceState();
    nlohmann::json data{
        {"active", surface.active},
        {"flatMap", surface.flatMap},
        {"flying", surface.explorer.flying},
        {"voxelGrid", surface.showVoxelGrid},
        {"flashlightMode", std::string{render::world::surfaceFlashlightModeIdentifier(surface.flashlightMode)}},
        {"altitudeMeters", surface.explorer.altitudeMeters},
        {"groundElevationMeters", surface.groundElevationMeters},
        {"cruiseMetersPerSecond", surface.cruiseMetersPerSecond},
        {"streamedChunkCount", surface.chunkStream.chunks.size()},
        {"visibleChunkCount", planet.surfaceVisibleChunkCount()},
        {"mixedChunkCount", planet.surfaceMixedChunkCount()},
        {"wallCount", planet.surfaceWallCount()},
    };
    if (surface.active && snapshot) {
        const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
        const auto direction = engine::surfaceExplorer::surfaceExplorerDirection(surface.explorer, radiusMeters);
        const auto geographic =
            simulation::sphere::computeGeographicCoordinatesDegrees({direction.x, direction.y, direction.z});
        const auto view =
            engine::surfaceExplorer::readSurfaceExplorerView(surface.explorer, radiusMeters, surface.relief.get());
        const auto lookWorld = engine::surfaceExplorer::surfaceDirectionToWorld(surface.explorer, view.look);
        data["latitudeDegrees"] = geographic.latitudeDegrees;
        data["longitudeDegrees"] = geographic.longitudeDegrees;
        data["yawRadians"] = surface.explorer.yawRadians;
        data["pitchRadians"] = surface.explorer.pitchRadians;
        data["chartYawRadians"] = engine::surfaceExplorer::surfaceChartYawRadians(surface.explorer);
        data["chartMeters"] = {surface.explorer.chartMeters.x, surface.explorer.chartMeters.y};
        data["surfaceGridOriginCells"] = {surface.explorer.surfaceGridOriginCells.x,
                                          surface.explorer.surfaceGridOriginCells.y};
        data["unitDirection"] = {direction.x, direction.y, direction.z};
        data["lookDirectionUnit"] = {lookWorld.x, lookWorld.y, lookWorld.z};
        static const auto orbitConfiguration = simulation::astronomy::makeInitialOrbitConfiguration();
        const auto sky = simulation::astronomy::evaluatePlanetSkyAstronomy(
            orbitConfiguration, snapshot->sample->time.elapsedSeconds.toSimulationClock());
        const glm::dvec3 eyeWorld = engine::surfaceExplorer::surfaceDirectionToWorld(
            surface.explorer, view.eyeMeters + glm::dvec3{0.0, radiusMeters, 0.0});
        const auto moon = simulation::astronomy::observeMoon(sky, {eyeWorld.x, eyeWorld.y, eyeWorld.z});
        data["sunDirectionUnit"] = {sky.planet.sunDirectionUnit.coordinateX, sky.planet.sunDirectionUnit.coordinateY,
                                    sky.planet.sunDirectionUnit.coordinateZ};
        data["moonDirectionUnit"] = {moon.directionUnit.coordinateX, moon.directionUnit.coordinateY,
                                     moon.directionUnit.coordinateZ};
        data["localElapsedSeconds"] = surface.localElapsedSeconds;
        data["surfaceSkinTemperatureKelvin"] = surface.surfaceSkinTemperatureKelvin;
        data["hasActiveSurfaceFlow"] = surface.hasActiveSurfaceFlow;
        data["dynamicVoxelCount"] = surface.dynamicVoxels ? surface.dynamicVoxels->size() : 0U;
        data["volumetricPlumeCount"] = surface.activeVolumetricPlumeCount;
        data["activeSeismicWaveCount"] = surface.activeSeismicWaveCount;
        data["activeFissureCount"] = surface.activeFissureCount;
        data["activeRockfallBoulderCount"] = surface.activeRockfallBoulderCount;
        data["seismicPeakGroundAccelerationMetersPerSecondSquared"] =
            surface.seismicPeakGroundAccelerationMetersPerSecondSquared;
        data["latestSeismicMagnitude"] = surface.latestSeismicMagnitude;
        if (surface.activeInboundBolide) {
            data["inboundBolideRemainingSeconds"] = surface.activeInboundBolide->remainingSeconds;
            data["inboundBolideDistanceMeters"] = surface.activeInboundBolide->surfaceDistanceMeters;
        }
        if (surface.nearestActiveFault && surface.nearestActiveFault->foundActiveFault) {
            const auto& fault = *surface.nearestActiveFault;
            nlohmann::json faultJson{
                {"latitudeDegrees", fault.latitudeDegrees},
                {"longitudeDegrees", fault.longitudeDegrees},
                {"unitDirection", {fault.unitDirection.x, fault.unitDirection.y, fault.unitDirection.z}},
                {"greatCircleDistanceMeters", fault.greatCircleDistanceMeters},
                {"strainRatePerSecond", fault.strainRatePerSecond},
                {"plasticDamage", fault.plasticDamage},
                {"hasUpcomingNaturalQuake", fault.hasUpcomingNaturalQuake},
            };
            if (fault.hasUpcomingNaturalQuake) {
                faultJson["nextNaturalQuakeEtaSeconds"] = fault.nextNaturalQuakeEtaSeconds;
                faultJson["nextNaturalQuakeMomentMagnitude"] = fault.nextNaturalQuakeMomentMagnitude;
            }
            data["nearestActiveFault"] = std::move(faultJson);
        }
    }
    return data;
}

} // namespace derivean::application
