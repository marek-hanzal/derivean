#pragma once

#include "surface-chunk-cache/schema/CachedDynamicChunkBase.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <glm/vec4.hpp>

namespace derivean::render::world {

[[nodiscard]] bool continuousHeightfieldChunkOverlapsFlow(
    glm::vec4 chunk, const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) noexcept;

[[nodiscard]] bool canCacheDynamicContinuousHeightfield(
    const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, glm::vec4 chunk,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters) noexcept;

void buildDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseOutput, glm::vec4 chunk,
                                           const engine::surfaceExplorer::SurfaceRelief& relief,
                                           const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                           const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                           const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                           double radiusMeters);

void reprojectDynamicContinuousHeightfieldBase(CachedDynamicChunkBase& baseInOut,
                                               const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                               const engine::surfaceExplorer::SurfaceExplorer& explorer) noexcept;

void bakeDynamicContinuousHeightfieldFromBase(
    CachedSurfaceChunkGeometry& output, const CachedDynamicChunkBase& base,
    const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow, bool hasActiveWater = true,
    const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary = nullptr, double radiusMeters = 0.0,
    bool omitCachedStaticOpaquePass = false);

} // namespace derivean::render::world
