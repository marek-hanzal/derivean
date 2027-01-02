#pragma once

#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-inspection/constant/SurfaceInspectionConstants.hpp"
#include "surface-inspection/schema/LiveMesoInspectionSampler.hpp"
#include "surface-inspection/schema/SurfaceInspectionTargetKind.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-thermal-cycle/schema/SurfaceThermalCycleContext.hpp"

#include <glm/vec3.hpp>
#include <optional>
#include <string_view>

namespace derivean::engine::surfaceInspection {

// Pure read-only inspection request over committed surface state. Select the target with targetKind:
// ScreenRay unprojects (screenNormalizedX, screenNormalizedY) through the live explorer camera; WorldRay uses an
// explicit planet-centered ray; GeographicPoint inspects the surface directly under latitude/longitude.
struct SurfacePointInspectionQuery {
    SurfaceInspectionTargetKind targetKind = SurfaceInspectionTargetKind::ScreenRay;
    surfaceExplorer::SurfaceExplorer explorer{};
    double planetRadiusMeters = surfaceExplorer::defaultPlanetReferenceRadiusMeters;
    double screenNormalizedX = 0.5;
    double screenNormalizedY = 0.5;
    double viewportAspectRatio = 16.0 / 9.0;
    double verticalFieldOfViewRadians = surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians;
    glm::dvec3 rayOriginWorldMeters{0.0, 0.0, 0.0};
    glm::dvec3 rayDirectionWorldUnit{0.0, -1.0, 0.0};
    double latitudeDegrees = 0.0;
    double longitudeDegrees = 0.0;
    double maximumDistanceMeters = defaultSurfaceInspectionMaximumDistanceMeters;
    double planetaryTimeSeconds = 0.0;
    LiveMesoInspectionSampler liveMesoSampler{};
    const surfaceExplorer::LocalSignedDistanceCollisionField* bandASignedDistanceField = nullptr;
    // Optional host override (the @sandbox active island); empty derives the scene from the dominant archetype.
    std::string_view activeSandboxSceneIdentifier{};
    // Optional astronomical and cloud context for live Day-Time seasonal and diurnal surface temperature evaluation.
    std::optional<surfaceThermalCycle::SurfaceThermalCycleContext> thermalCycleContext{};
};

} // namespace derivean::engine::surfaceInspection
