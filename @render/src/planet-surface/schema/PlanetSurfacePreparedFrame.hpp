#pragma once

#include "planet-surface/schema/MagmaCrustShaderUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceSkyUniforms.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "surface-explorer/schema/SurfaceExplorerView.hpp"

#include <glm/vec3.hpp>

namespace derivean::render::world {

// Per-frame camera view, display clock, and surface/sky uniforms computed prior to geometry baking and pass encoding.
struct PlanetSurfacePreparedFrame {
    double displayTimeSeconds = 0.0;
    engine::surfaceExplorer::SurfaceExplorerView explorerView{};
    glm::dvec3 cameraViewUp{0.0, 1.0, 0.0};
    float verticalFieldOfViewRadians = 0.0f;
    float aspectRatio = 1.0f;
    PlanetSurfaceUniforms surfaceUniforms{};
    PlanetSurfaceSkyUniforms skyUniforms{};
    MagmaCrustShaderUniforms magmaCrustUniforms{};
};

} // namespace derivean::render::world
