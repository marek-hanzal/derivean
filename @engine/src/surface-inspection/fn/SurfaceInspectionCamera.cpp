#include "surface-inspection/fn/SurfaceInspectionCamera.hpp"

#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>

namespace derivean::engine::surfaceInspection {

glm::dvec3 convertSurfaceChartPointToWorld(const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                           glm::dvec3 chartPointMeters) noexcept {
    const glm::dvec3 localFromCenterMeters = chartPointMeters + glm::dvec3{0.0, planetRadiusMeters, 0.0};
    return explorer.east * localFromCenterMeters.x + explorer.up * localFromCenterMeters.y +
           explorer.south * localFromCenterMeters.z;
}

glm::dvec3 convertWorldPointToSurfaceChart(const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
                                           glm::dvec3 worldPointMeters) noexcept {
    return glm::dvec3{
        glm::dot(worldPointMeters, explorer.east),
        glm::dot(worldPointMeters, explorer.up) - planetRadiusMeters,
        glm::dot(worldPointMeters, explorer.south),
    };
}

std::optional<glm::dvec2> convertWorldDirectionToChartMeters(const surfaceExplorer::SurfaceExplorer& explorer,
                                                             double planetRadiusMeters,
                                                             glm::dvec3 worldDirection) noexcept {
    const double directionLength = glm::length(worldDirection);
    if (!std::isfinite(directionLength) || directionLength <= 1.0e-12 || !std::isfinite(planetRadiusMeters) ||
        !(planetRadiusMeters > 0.0)) {
        return std::nullopt;
    }
    const glm::dvec3 unitDirection = worldDirection / directionLength;
    const double upComponent = glm::dot(unitDirection, explorer.up);
    if (!std::isfinite(upComponent) || upComponent <= 1.0e-6) {
        return std::nullopt;
    }
    const double chartEastMeters = planetRadiusMeters * glm::dot(unitDirection, explorer.east) / upComponent;
    const double chartSouthMeters = planetRadiusMeters * glm::dot(unitDirection, explorer.south) / upComponent;
    if (!std::isfinite(chartEastMeters) || !std::isfinite(chartSouthMeters)) {
        return std::nullopt;
    }
    return glm::dvec2{chartEastMeters, chartSouthMeters};
}

SurfaceInspectionRay buildSurfaceInspectionScreenRay(const surfaceExplorer::SurfaceExplorer& explorer,
                                                     double planetRadiusMeters,
                                                     const surfaceExplorer::SurfaceRelief* relief,
                                                     double screenNormalizedX, double screenNormalizedY,
                                                     double viewportAspectRatio,
                                                     double verticalFieldOfViewRadians) noexcept {
    const surfaceExplorer::SurfaceExplorerView view =
        surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, relief);
    const glm::dvec3 viewUpChart = glm::normalize(glm::cross(view.right, view.look));
    const double safeAspectRatio =
        (std::isfinite(viewportAspectRatio) && viewportAspectRatio > 1.0e-4) ? viewportAspectRatio : (16.0 / 9.0);
    const double clampedFieldOfViewRadians =
        std::clamp(std::isfinite(verticalFieldOfViewRadians) ? verticalFieldOfViewRadians : 1.082104136, 0.05, 3.0);
    const double tangentHalfFieldOfView = std::tan(0.5 * clampedFieldOfViewRadians);
    const double clampedScreenX = std::clamp(std::isfinite(screenNormalizedX) ? screenNormalizedX : 0.5, 0.0, 1.0);
    const double clampedScreenY = std::clamp(std::isfinite(screenNormalizedY) ? screenNormalizedY : 0.5, 0.0, 1.0);
    const double normalizedDeviceX = clampedScreenX * 2.0 - 1.0;
    const double normalizedDeviceY = 1.0 - clampedScreenY * 2.0;

    const glm::dvec3 directionChart =
        glm::normalize(view.look + view.right * (normalizedDeviceX * safeAspectRatio * tangentHalfFieldOfView) +
                       viewUpChart * (normalizedDeviceY * tangentHalfFieldOfView));
    const glm::dvec3 originWorldMeters = convertSurfaceChartPointToWorld(explorer, planetRadiusMeters, view.eyeMeters);
    const glm::dvec3 directionWorldUnit =
        glm::normalize(surfaceExplorer::surfaceDirectionToWorld(explorer, directionChart));
    return SurfaceInspectionRay{
        .originWorldMeters = originWorldMeters,
        .directionWorldUnit = directionWorldUnit,
    };
}

std::optional<glm::dvec2> projectSurfaceInspectionPointToScreen(const surfaceExplorer::SurfaceExplorer& explorer,
                                                                double planetRadiusMeters,
                                                                const surfaceExplorer::SurfaceRelief* relief,
                                                                glm::dvec3 worldPointMeters, double viewportAspectRatio,
                                                                double verticalFieldOfViewRadians) noexcept {
    if (!std::isfinite(worldPointMeters.x) || !std::isfinite(worldPointMeters.y) ||
        !std::isfinite(worldPointMeters.z) || !std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0)) {
        return std::nullopt;
    }
    const surfaceExplorer::SurfaceExplorerView view =
        surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, relief);
    const glm::dvec3 viewUpChart = glm::normalize(glm::cross(view.right, view.look));
    const glm::dvec3 targetChartMeters =
        convertWorldPointToSurfaceChart(explorer, planetRadiusMeters, worldPointMeters);
    const glm::dvec3 relativeChartMeters = targetChartMeters - view.eyeMeters;
    const double depthAlongLookMeters = glm::dot(relativeChartMeters, view.look);
    if (!std::isfinite(depthAlongLookMeters) || depthAlongLookMeters <= 0.06) {
        return std::nullopt;
    }
    const double safeAspectRatio =
        (std::isfinite(viewportAspectRatio) && viewportAspectRatio > 1.0e-4) ? viewportAspectRatio : (16.0 / 9.0);
    const double clampedFieldOfViewRadians =
        std::clamp(std::isfinite(verticalFieldOfViewRadians) ? verticalFieldOfViewRadians : 1.082104136, 0.05, 3.0);
    const double tangentHalfFieldOfView = std::tan(0.5 * clampedFieldOfViewRadians);
    const double horizontalSpanMeters = depthAlongLookMeters * tangentHalfFieldOfView * safeAspectRatio;
    const double verticalSpanMeters = depthAlongLookMeters * tangentHalfFieldOfView;
    if (!(horizontalSpanMeters > 0.0) || !(verticalSpanMeters > 0.0)) {
        return std::nullopt;
    }
    const double normalizedDeviceX = glm::dot(relativeChartMeters, view.right) / horizontalSpanMeters;
    const double normalizedDeviceY = glm::dot(relativeChartMeters, viewUpChart) / verticalSpanMeters;
    const double screenNormalizedX = 0.5 * (normalizedDeviceX + 1.0);
    const double screenNormalizedY = 0.5 * (1.0 - normalizedDeviceY);
    if (!std::isfinite(screenNormalizedX) || !std::isfinite(screenNormalizedY)) {
        return std::nullopt;
    }
    return glm::dvec2{screenNormalizedX, screenNormalizedY};
}

} // namespace derivean::engine::surfaceInspection
