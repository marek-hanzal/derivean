#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-inspection/schema/SurfaceInspectionRay.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <optional>

namespace derivean::engine::surfaceInspection {

// Chart-local Cartesian point (east, radial up, south; origin on the sphere at the chart anchor) -> planet-centered.
[[nodiscard]] glm::dvec3 convertSurfaceChartPointToWorld(const surfaceExplorer::SurfaceExplorer& explorer,
                                                         double planetRadiusMeters,
                                                         glm::dvec3 chartPointMeters) noexcept;

// Planet-centered point -> chart-local Cartesian point (inverse of convertSurfaceChartPointToWorld).
[[nodiscard]] glm::dvec3 convertWorldPointToSurfaceChart(const surfaceExplorer::SurfaceExplorer& explorer,
                                                         double planetRadiusMeters,
                                                         glm::dvec3 worldPointMeters) noexcept;

// Planet-centered direction -> gnomonic chart meters (east, south) used by SurfaceExplorer::chartMeters and the
// live Meso tile pool. Returns nullopt on the far hemisphere of the chart.
[[nodiscard]] std::optional<glm::dvec2> convertWorldDirectionToChartMeters(
    const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, glm::dvec3 worldDirection) noexcept;

// Exact pinhole unprojection of a normalized viewport coordinate (0,0 = top-left) through the rendered camera.
[[nodiscard]] SurfaceInspectionRay buildSurfaceInspectionScreenRay(const surfaceExplorer::SurfaceExplorer& explorer,
                                                                   double planetRadiusMeters,
                                                                   const surfaceExplorer::SurfaceRelief* relief,
                                                                   double screenNormalizedX, double screenNormalizedY,
                                                                   double viewportAspectRatio,
                                                                   double verticalFieldOfViewRadians) noexcept;

// Projects a planet-centered point into normalized viewport coordinates; nullopt when behind the camera.
[[nodiscard]] std::optional<glm::dvec2> projectSurfaceInspectionPointToScreen(
    const surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters,
    const surfaceExplorer::SurfaceRelief* relief, glm::dvec3 worldPointMeters, double viewportAspectRatio,
    double verticalFieldOfViewRadians) noexcept;

} // namespace derivean::engine::surfaceInspection
