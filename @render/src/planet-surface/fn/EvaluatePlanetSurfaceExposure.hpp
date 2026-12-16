#pragma once

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Meters center-weighted physical scene luminance across the 3D surface camera frustum from the
// authoritative surface relief, local surface flow snapshot, and solar illumination.
[[nodiscard]] float evaluatePlanetSurfaceCameraExposure(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                        const engine::surfaceExplorer::SurfaceExplorerView& view,
                                                        const glm::dvec3& viewUp, double planetRadiusMeters,
                                                        float tangentHalfFieldOfView, float aspectRatio,
                                                        const SpaceSkyLayout& skyLayout,
                                                        const engine::surfaceExplorer::SurfaceRelief* relief,
                                                        const PlanetSurfaceDrawOptions& options) noexcept;

// Evaluates continuous target exposure and advances base-2 logarithmic temporal eye adaptation.
[[nodiscard]] float resolveAdaptedPlanetSurfaceCameraExposure(
    CameraExposureAdaptationState& adaptationState, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    const engine::surfaceExplorer::SurfaceExplorerView& view, const glm::dvec3& viewUp, double planetRadiusMeters,
    float tangentHalfFieldOfView, float aspectRatio, const SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief* relief, const PlanetSurfaceDrawOptions& options,
    double frameDeltaSeconds, float& targetExposureScaleOut) noexcept;

} // namespace derivean::render::world
