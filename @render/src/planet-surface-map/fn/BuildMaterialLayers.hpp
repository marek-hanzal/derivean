#pragma once

#include "camera/schema/OrbitalDiagnosticOverlayMode.hpp"
#include "material-slice/schema/VolumeReading.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"

#include <span>

namespace derivean::render::world {

// A missing point uses its material color when supplied, otherwise the neutral silicate swatch.
void colorMaterialQuantity(PlanetSurfaceMapLayer& layer, engine::camera::OrbitalDiagnosticOverlayMode mode,
                           std::span<const glm::vec4> missingColors = {});

void buildMaterialLayers(PlanetSurfaceMap& slice, std::span<const engine::VolumeReading> readings);

} // namespace derivean::render::world
