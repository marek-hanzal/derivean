#pragma once

#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/schema/ResolvedSurfaceInspectionRequest.hpp"

#include <cmath>
#include <expected>
#include <optional>
#include <string>

namespace derivean::engine::surfaceInspection {

// Decodes and validates MCP arguments for game_inspect_surface_point without coupling @engine to a JSON library.
template <typename JsonObject>
[[nodiscard]] std::expected<ResolvedSurfaceInspectionRequest, std::string> parseSurfaceInspectionMcpArguments(
    const JsonObject& arguments) {
    const bool hasScreenX = arguments.contains("screenNormalizedX");
    const bool hasScreenY = arguments.contains("screenNormalizedY");
    const bool hasLatitude = arguments.contains("latitudeDegrees");
    const bool hasLongitude = arguments.contains("longitudeDegrees");
    if ((hasScreenX != hasScreenY) || (hasLatitude != hasLongitude)) {
        return std::unexpected(
            "Specify screenNormalizedX and screenNormalizedY together, or latitudeDegrees and longitudeDegrees "
            "together.");
    }
    if ((hasScreenX || hasScreenY) && (hasLatitude || hasLongitude)) {
        return std::unexpected("Specify either screen coordinates or geographic coordinates, not both.");
    }

    ResolvedSurfaceInspectionRequest request{};
    request.maximumDistanceMeters =
        arguments.value("maximumDistanceMeters", defaultSurfaceInspectionMaximumDistanceMeters);
    if (!std::isfinite(request.maximumDistanceMeters) || !(request.maximumDistanceMeters > 0.0) ||
        request.maximumDistanceMeters > absoluteSurfaceInspectionMaximumDistanceMeters) {
        return std::unexpected("maximumDistanceMeters must be finite and in (0, 250000].");
    }
    if (arguments.contains("showOverlay")) {
        request.showOverlay = arguments.at("showOverlay").template get<bool>();
    }
    if (hasLatitude && hasLongitude) {
        request.geographicMode = true;
        request.firstCoordinate = arguments.at("latitudeDegrees").template get<double>();
        request.secondCoordinate = arguments.at("longitudeDegrees").template get<double>();
        if (!std::isfinite(request.firstCoordinate) || !std::isfinite(request.secondCoordinate) ||
            request.firstCoordinate < -90.0 || request.firstCoordinate > 90.0) {
            return std::unexpected("latitudeDegrees must be in [-90, 90] and longitudeDegrees must be finite.");
        }
        return request;
    }

    request.geographicMode = false;
    request.firstCoordinate = arguments.value("screenNormalizedX", 0.5);
    request.secondCoordinate = arguments.value("screenNormalizedY", 0.5);
    if (!std::isfinite(request.firstCoordinate) || !std::isfinite(request.secondCoordinate) ||
        request.firstCoordinate < 0.0 || request.firstCoordinate > 1.0 || request.secondCoordinate < 0.0 ||
        request.secondCoordinate > 1.0) {
        return std::unexpected("screenNormalizedX and screenNormalizedY must be in [0.0, 1.0].");
    }
    return request;
}

} // namespace derivean::engine::surfaceInspection
