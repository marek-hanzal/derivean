#include "application/service/SandboxApplication.hpp"

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/fn/BuildSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/FormatSurfacePointInspectionReport.hpp"
#include "surface-inspection/fn/ParseSurfaceInspectionMcpArguments.hpp"
#include "surface-inspection/schema/SurfacePointInspectionQuery.hpp"

#include <SDL3/SDL_clipboard.h>
#include <algorithm>
#include <cmath>
#include <nlohmann/json.hpp>
#include <string>

namespace derivean::sandbox {

std::expected<engine::surfaceInspection::SurfacePointInspectionReport, std::string> SandboxApplication::
    inspectSurfacePoint(bool geographicMode, double firstCoordinate, double secondCoordinate,
                        double maximumDistanceMeters, std::optional<bool> showOverlay) {
    if (!world_.isInitialized()) {
        return std::unexpected("Sandbox world is not initialized.");
    }
    if (!std::isfinite(maximumDistanceMeters) || !(maximumDistanceMeters > 0.0) ||
        maximumDistanceMeters > engine::surfaceInspection::absoluteSurfaceInspectionMaximumDistanceMeters) {
        return std::unexpected("maximumDistanceMeters must be finite and in (0, 250000].");
    }
    if (geographicMode) {
        if (!std::isfinite(firstCoordinate) || !std::isfinite(secondCoordinate) || firstCoordinate < -90.0 ||
            firstCoordinate > 90.0) {
            return std::unexpected("latitudeDegrees must be in [-90, 90] and longitudeDegrees must be finite.");
        }
    } else {
        if (!std::isfinite(firstCoordinate) || !std::isfinite(secondCoordinate) || firstCoordinate < 0.0 ||
            firstCoordinate > 1.0 || secondCoordinate < 0.0 || secondCoordinate > 1.0) {
            return std::unexpected("screenNormalizedX and screenNormalizedY must be in [0.0, 1.0].");
        }
    }

    std::uint32_t widthPixels = 1U;
    std::uint32_t heightPixels = 1U;
    resolveActiveTargetPixelDimensions(widthPixels, heightPixels);
    const SDL_Rect stageViewport =
        userInterfaceInitialized_
            ? userInterface_.computeSurfaceViewportPixels(widthPixels, heightPixels, activeOptions_.hideUserInterface)
            : SDL_Rect{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};
    const double aspectRatio =
        stageViewport.h > 0 ? (static_cast<double>(stageViewport.w) / static_cast<double>(stageViewport.h)) : 1.6;

    const double basePlanetaryTimeSeconds = (world_.snapshot() != nullptr && world_.snapshot()->sample)
                                                ? world_.snapshot()->sample->time.elapsedSeconds.toDouble()
                                                : (4.568 * engine::surfaceInspection::secondsPerGigayear);

    const auto collisionField = surfaceRenderer_.latestCollisionField();
    engine::surfaceInspection::SurfacePointInspectionQuery query{};
    query.targetKind = geographicMode ? engine::surfaceInspection::SurfaceInspectionTargetKind::GeographicPoint
                                      : engine::surfaceInspection::SurfaceInspectionTargetKind::ScreenRay;
    query.explorer = world_.explorer();
    query.planetRadiusMeters = world_.planetRadiusMeters();
    query.screenNormalizedX = geographicMode ? 0.5 : firstCoordinate;
    query.screenNormalizedY = geographicMode ? 0.5 : secondCoordinate;
    query.viewportAspectRatio = aspectRatio;
    query.verticalFieldOfViewRadians = engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians;
    query.latitudeDegrees = geographicMode ? firstCoordinate : 0.0;
    query.longitudeDegrees = geographicMode ? secondCoordinate : 0.0;
    query.maximumDistanceMeters = maximumDistanceMeters;
    query.planetaryTimeSeconds = basePlanetaryTimeSeconds + world_.localElapsedSeconds();
    query.liveMesoSampler = surfaceRenderer_.liveMesoInspectionSampler();
    query.bandASignedDistanceField = collisionField.get();
    query.activeSandboxSceneIdentifier = world_.activeSceneDescriptor().identifier;
    query.thermalCycleContext = world_.buildThermalCycleContext();

    auto report = engine::surfaceInspection::buildSurfacePointInspectionReport(query, world_.relief().get());
    if (showOverlay.has_value()) {
        if (*showOverlay) {
            surfaceInspectionReport_ = report;
            surfaceInspectorVisible_ = true;
            ++surfaceInspectionReportRevision_;
            releasePointerLock(activeWindow_);
        } else {
            surfaceInspectorVisible_ = false;
            surfaceInspectionReport_.reset();
            ++surfaceInspectionReportRevision_;
        }
        synchronizeInterface();
    }
    return report;
}

std::expected<nlohmann::json, std::string> SandboxApplication::handleInspectSurfacePointMcp(
    const nlohmann::json& arguments) {
    auto request = engine::surfaceInspection::parseSurfaceInspectionMcpArguments(arguments);
    if (!request) {
        return std::unexpected(std::move(request.error()));
    }
    auto report = inspectSurfacePoint(request->geographicMode, request->firstCoordinate, request->secondCoordinate,
                                      request->maximumDistanceMeters, request->showOverlay);
    if (!report) {
        return std::unexpected(std::move(report.error()));
    }
    nlohmann::json payload =
        nlohmann::json::parse(engine::surfaceInspection::formatSurfacePointInspectionJson(*report));
    payload["overlayVisible"] = surfaceInspectorVisible_;
    return payload;
}

void SandboxApplication::toggleSurfaceInspector(SDL_Window* window) {
    if (surfaceInspectorVisible_) {
        closeSurfaceInspector();
        return;
    }
    releasePointerLock(window);
    if (auto report = inspectSurfacePoint(
            false, 0.5, 0.5, engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters, true);
        !report) {
        showToast(report.error(), true);
    }
}

void SandboxApplication::closeSurfaceInspector() {
    if (!surfaceInspectorVisible_ && !surfaceInspectionReport_.has_value()) {
        return;
    }
    surfaceInspectorVisible_ = false;
    surfaceInspectionReport_.reset();
    ++surfaceInspectionReportRevision_;
    synchronizeInterface();
}

void SandboxApplication::copySurfaceInspectionReport() {
    if (!surfaceInspectionReport_.has_value()) {
        return;
    }
    const std::string summary =
        engine::surfaceInspection::formatSurfacePointInspectionClipboardSummary(*surfaceInspectionReport_);
    if (SDL_SetClipboardText(summary.c_str())) {
        showToast("Copied surface inspection report to clipboard.");
    } else {
        showToast("Could not copy surface inspection report to clipboard.", true);
    }
}

void SandboxApplication::inspectSurfaceAtLogicalPoint(float logicalCoordinateX, float logicalCoordinateY,
                                                      bool hideUserInterface) {
    std::uint32_t widthPixels = 1U;
    std::uint32_t heightPixels = 1U;
    resolveActiveTargetPixelDimensions(widthPixels, heightPixels);
    const SDL_Rect stageViewport =
        userInterfaceInitialized_
            ? userInterface_.computeSurfaceViewportPixels(widthPixels, heightPixels, hideUserInterface)
            : SDL_Rect{0, 0, static_cast<int>(widthPixels), static_cast<int>(heightPixels)};
    if (stageViewport.w <= 0 || stageViewport.h <= 0) {
        return;
    }
    const double density =
        userInterfaceInitialized_
            ? static_cast<double>(userInterface_.displayDensityScale())
            : (activeWindow_ != nullptr ? static_cast<double>(std::max(SDL_GetWindowPixelDensity(activeWindow_), 1.0f))
                                        : 1.0);
    const double pixelX = static_cast<double>(logicalCoordinateX) * density;
    const double pixelY = static_cast<double>(logicalCoordinateY) * density;
    const double normalizedX =
        std::clamp((pixelX - static_cast<double>(stageViewport.x)) / static_cast<double>(stageViewport.w), 0.0, 1.0);
    const double normalizedY =
        std::clamp((pixelY - static_cast<double>(stageViewport.y)) / static_cast<double>(stageViewport.h), 0.0, 1.0);
    if (auto report =
            inspectSurfacePoint(false, normalizedX, normalizedY,
                                engine::surfaceInspection::defaultSurfaceInspectionMaximumDistanceMeters, true);
        !report) {
        showToast(report.error(), true);
    }
}

} // namespace derivean::sandbox
