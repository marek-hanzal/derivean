#pragma once

#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/schema/SpaceSkyLayout.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

struct PlanetaryReliefElevationBounds {
    double lowestElevationMeters = 0.0;
    double highestElevationMeters = 0.0;
};

[[nodiscard]] PlanetaryReliefElevationBounds evaluatePlanetaryReliefElevationBounds(
    const engine::surfaceExplorer::SurfaceRelief* relief) noexcept;

[[nodiscard]] PlanetSurfaceUniforms buildPlanetSurfaceUniforms(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                               const engine::surfaceExplorer::SurfaceExplorerView& view,
                                                               const glm::dvec3& viewUp, double radiusMeters,
                                                               float aspectRatio, float verticalFieldOfView,
                                                               const SpaceSkyLayout& skyLayout,
                                                               const PlanetSurfaceDrawOptions& options,
                                                               float cameraExposureScale = 0.94f) noexcept;

[[nodiscard]] PlanetSurfaceUniforms withAmbientMoltenSkinUniforms(
    PlanetSurfaceUniforms uniforms, const engine::surfaceExplorer::SurfaceRelief* relief,
    CachedAmbientMoltenSkinScan* scanCache = nullptr) noexcept;

[[nodiscard]] PlanetSurfaceSkyUniforms buildPlanetSurfaceSkyUniforms(
    const engine::surfaceExplorer::SurfaceExplorer& explorer, const engine::surfaceExplorer::SurfaceExplorerView& view,
    const glm::dvec3& viewUp, double radiusMeters, float tangentHalfAngle, float aspectRatio,
    const SpaceSkyLayout& skyLayout, const PlanetSurfaceDrawOptions& options, float cameraExposureScale = 0.94f,
    const engine::surfaceExplorer::SurfaceRelief* relief = nullptr,
    const PlanetaryReliefElevationBounds* precomputedReliefBounds = nullptr) noexcept;

} // namespace derivean::render::world
