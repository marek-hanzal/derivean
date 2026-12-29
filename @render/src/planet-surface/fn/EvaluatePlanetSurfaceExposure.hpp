#pragma once

#include "planet-surface/fn/CachePlanetSurfaceExposureMetering.hpp"
#include "planet-surface/schema/PlanetSurfaceDrawOptions.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "world/schema/CameraExposureAdaptationState.hpp"

#include <glm/vec3.hpp>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::render::world {

// Meters center-weighted physical scene luminance across the 3D surface camera frustum from the
// authoritative surface relief, local surface flow snapshot, and solar illumination.
[[nodiscard]] float evaluatePlanetSurfaceCameraExposure(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double planetRadiusMeters, float tangentHalfFieldOfView, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, core::WorkQueue* workQueue = nullptr) noexcept;

// Evaluates continuous target exposure and advances base-2 logarithmic temporal eye adaptation.
[[nodiscard]] float resolveAdaptedPlanetSurfaceCameraExposure(
    CameraExposureAdaptationState& adaptationState, detail::CachedSurfaceExposureMetering& cachedMetering,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double planetRadiusMeters, float tangentHalfFieldOfView, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const PlanetSurfaceDrawOptions& options, double frameDeltaSeconds, float& targetExposureScaleOut,
    core::WorkQueue* workQueue = nullptr) noexcept;

} // namespace derivean::render::world
