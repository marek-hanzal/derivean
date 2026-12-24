#pragma once

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "regional-surface-geometry/schema/RegionalSurfaceGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <span>
#include <vector>

namespace derivean::render::world {

// Builds raw roof/gap/water scratch records for a subset of visible chunks without finalizing draw offsets.
void populateRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, std::span<const glm::vec4> chunks,
                                     const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                     const engine::surfaceExplorer::SurfaceRelief* relief,
                                     core::WorkQueue* workQueue = nullptr,
                                     std::vector<RegionalSurfaceGeometry>* scratchBatches = nullptr);

// Packs roof/gap/water scratch buffers into drawWords and updates uniform offsets.
void finalizeRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms);

void buildRegionalSurfaceGeometry(RegionalSurfaceGeometry& geometry, PlanetSurfaceUniforms& uniforms,
                                  std::span<const glm::vec4> chunks,
                                  const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                  const engine::surfaceExplorer::SurfaceRelief* relief,
                                  core::WorkQueue* workQueue = nullptr,
                                  std::vector<RegionalSurfaceGeometry>* scratchBatches = nullptr);

} // namespace derivean::render::world
