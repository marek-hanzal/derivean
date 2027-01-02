#pragma once

#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "planet-persistence/schema/PlayerSessionState.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"

#include <cmath>
#include <expected>
#include <glm/geometric.hpp>
#include <numbers>
#include <string>

namespace derivean::engine::planetPersistence {
namespace detail {

[[nodiscard]] inline bool isFiniteVector3Double(const core::Vector3Double& vector) noexcept {
    return std::isfinite(vector.coordinateX) && std::isfinite(vector.coordinateY) && std::isfinite(vector.coordinateZ);
}

[[nodiscard]] inline bool isValidNonZeroGlmVector(const glm::dvec3& vector) noexcept {
    if (!std::isfinite(vector.x) || !std::isfinite(vector.y) || !std::isfinite(vector.z)) {
        return false;
    }
    return glm::dot(vector, vector) > 1.0e-12;
}

} // namespace detail

[[nodiscard]] inline std::expected<void, std::string> validatePlayerSessionState(const PlayerSessionState& session) {
    const auto& view = session.orbitalView;
    const auto& orientation = view.orbitalOrientation;
    if (!std::isfinite(view.longitudeRadians) || !std::isfinite(view.latitudeRadians) ||
        !std::isfinite(orientation.scalarW) || !std::isfinite(orientation.vectorX) ||
        !std::isfinite(orientation.vectorY) || !std::isfinite(orientation.vectorZ)) {
        return std::unexpected("Non-finite orbital camera orientation in player session");
    }
    const double quaternionNormSquared =
        orientation.scalarW * orientation.scalarW + orientation.vectorX * orientation.vectorX +
        orientation.vectorY * orientation.vectorY + orientation.vectorZ * orientation.vectorZ;
    if (!std::isfinite(quaternionNormSquared) || quaternionNormSquared <= 1.0e-12) {
        return std::unexpected("Degenerate orbital camera quaternion in player session");
    }
    if (!std::isfinite(view.zoom) || view.zoom <= 0.0 || view.zoom > camera::maximumOrbitalZoom) {
        return std::unexpected("Orbital zoom out of supported range in player session");
    }
    if (!std::isfinite(view.flatZoom) || view.flatZoom < 1.0 ||
        view.flatZoom > static_cast<double>(camera::maximumOrbitalFlatZoom)) {
        return std::unexpected("Flat map zoom out of supported range in player session");
    }
    if (!std::isfinite(view.flatCenterLongitudeRadians) || !std::isfinite(view.flatCenterLatitudeRadians)) {
        return std::unexpected("Non-finite flat map center coordinates in player session");
    }
    if (view.selection.has_value()) {
        const auto& selection = *view.selection;
        if (!detail::isFiniteVector3Double(selection.positionMeters) ||
            !detail::isFiniteVector3Double(selection.surfaceDirectionUnit) || !std::isfinite(selection.depthMeters) ||
            selection.depthMeters < 0.0) {
            return std::unexpected("Invalid orbital selection coordinates in player session");
        }
        const double directionLengthSquared =
            selection.surfaceDirectionUnit.coordinateX * selection.surfaceDirectionUnit.coordinateX +
            selection.surfaceDirectionUnit.coordinateY * selection.surfaceDirectionUnit.coordinateY +
            selection.surfaceDirectionUnit.coordinateZ * selection.surfaceDirectionUnit.coordinateZ;
        if (!std::isfinite(directionLengthSquared) || directionLengthSquared <= 1.0e-12) {
            return std::unexpected("Degenerate orbital selection direction in player session");
        }
    }

    const auto& explorer = session.surfaceExplorer;
    if (!detail::isValidNonZeroGlmVector(explorer.east) || !detail::isValidNonZeroGlmVector(explorer.up) ||
        !detail::isValidNonZeroGlmVector(explorer.south)) {
        return std::unexpected("Invalid surface explorer basis frame in player session");
    }
    constexpr double maximumPitchRadians = std::numbers::pi * 0.5 + 1.0e-6;
    if (!std::isfinite(explorer.chartMeters.x) || !std::isfinite(explorer.chartMeters.y) ||
        !std::isfinite(explorer.yawRadians) || !std::isfinite(explorer.pitchRadians) ||
        std::abs(explorer.pitchRadians) > maximumPitchRadians || !std::isfinite(explorer.altitudeMeters) ||
        explorer.altitudeMeters < 0.0 || explorer.altitudeMeters > surfaceExplorer::maximumSurfaceAltitudeMeters ||
        !std::isfinite(explorer.radialVelocityMetersPerSecond) ||
        !std::isfinite(explorer.horizontalVelocityMetersPerSecond.x) ||
        !std::isfinite(explorer.horizontalVelocityMetersPerSecond.y) ||
        !std::isfinite(explorer.absoluteFlightElevationMeters) ||
        !std::isfinite(explorer.synchronizedFlightAltitudeMeters) || explorer.synchronizedFlightAltitudeMeters < 0.0 ||
        explorer.synchronizedFlightAltitudeMeters > surfaceExplorer::maximumSurfaceAltitudeMeters) {
        return std::unexpected("Invalid surface explorer kinematics or bounds in player session");
    }
    if (explorer.terrainChartYawOffsetRadians.has_value() && !std::isfinite(*explorer.terrainChartYawOffsetRadians)) {
        return std::unexpected("Non-finite terrain chart yaw offset in player session");
    }
    if (!std::isfinite(session.surfaceCruiseMetersPerSecond) ||
        session.surfaceCruiseMetersPerSecond < surfaceExplorer::minimumFlightMetersPerSecond ||
        session.surfaceCruiseMetersPerSecond > surfaceExplorer::maximumCruiseMetersPerSecond) {
        return std::unexpected("Surface cruise speed out of supported range in player session");
    }
    if (!std::isfinite(session.surfaceLocalElapsedSeconds) || session.surfaceLocalElapsedSeconds < 0.0) {
        return std::unexpected("Invalid surface local elapsed time in player session");
    }
    constexpr std::uint32_t maximumFlashlightMode = 3U;
    if (session.surfaceFlashlightMode > maximumFlashlightMode) {
        return std::unexpected("Unknown surface flashlight mode in player session");
    }
    for (const auto& delta : session.liveSurfaceEditDeltas) {
        if (!detail::isFiniteVector3Double(delta.surfaceDirection) || !std::isfinite(delta.radialElevationMeters) ||
            !std::isfinite(delta.influenceRadiusMeters) || !std::isfinite(delta.materialMassKilograms) ||
            !std::isfinite(delta.specificInternalEnergyJoulesPerKilogram) ||
            !std::isfinite(delta.auxiliaryParameters[0]) || !std::isfinite(delta.auxiliaryParameters[1]) ||
            !std::isfinite(delta.auxiliaryParameters[2]) || !std::isfinite(delta.auxiliaryParameters[3])) {
            return std::unexpected("Non-finite surface edit delta parameter in player session");
        }
    }
    return {};
}

} // namespace derivean::engine::planetPersistence
