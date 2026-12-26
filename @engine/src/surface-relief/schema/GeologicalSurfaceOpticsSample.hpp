#pragma once

#include "surface-relief/schema/SurfaceMaterialLayerStack.hpp"
#include "surface-relief/schema/SurfaceOpticalProperties.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Evaluated continuous linear RGB diffuse albedo, physical micro-optical properties, un-smeared physical surface layer
// decomposition, and solid-crust blend weight.
struct GeologicalSurfaceOpticsSample {
    glm::vec3 matteAlbedoRgb{0.14f, 0.125f, 0.105f};
    SurfaceOpticalProperties opticalProperties{};
    SurfaceMaterialLayerStack layerStack{};
    float blendWeight = 0.0f;
    bool applied = false;
};

} // namespace derivean::engine::surfaceExplorer
