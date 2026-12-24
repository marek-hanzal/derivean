#pragma once

#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

void buildDynamicChunkBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk,
                           const engine::surfaceExplorer::SurfaceRelief& relief,
                           const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                           const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                           const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters);

void reprojectDynamicChunkBaseForFlowAnchor(CachedDynamicChunkBase& baseInOut,
                                            const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                            const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                            double radiusMeters) noexcept;

void bakeDynamicFlowChunkFromBase(CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
                                  const engine::surfaceExplorer::SurfaceRelief& relief,
                                  const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                  const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                  const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
                                  bool hasActiveWater = true, bool omitCachedStaticOpaquePass = false);

} // namespace derivean::render::world
