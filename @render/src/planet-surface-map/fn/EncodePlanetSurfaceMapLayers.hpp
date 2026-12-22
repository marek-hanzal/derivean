#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapBuildOptions.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMapScalarBuffers.hpp"
#include "surface-relief/fn/BuildAuthoritativeCrustalReliefData.hpp"

#include <functional>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::render::world {

// Encodes requested diagnostic scalar map layers and tangent vector overlays into surfaceMap.
// Returns false if cancelled before completion.
[[nodiscard]] bool populatePlanetSurfaceMapDiagnosticLayers(
    PlanetSurfaceMap& surfaceMap, const simulation::planetColumns::PlanetColumns& columns,
    const engine::surfaceExplorer::AuthoritativeCrustalReliefData& extractedRelief,
    const PlanetSurfaceMapScalarBuffers& scalarBuffers, const PlanetSurfaceMapBuildOptions& buildOptions,
    core::WorkQueue* workQueue, const std::function<bool()>& shouldCancel);

} // namespace derivean::render::world
