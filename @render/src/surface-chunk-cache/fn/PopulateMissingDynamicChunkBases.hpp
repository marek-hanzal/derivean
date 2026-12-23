#pragma once

#include "surface-chunk-cache/schema/SurfaceChunkCacheMaps.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

void populateMissingDynamicSurfaceChunkBases(std::span<const glm::vec4> dynamicCandidates,
                                             DynamicChunkBaseMap& dynamicBases,
                                             SurfaceChunkGeometryMap& dynamicBakedEntries, std::uint64_t frameCounter,
                                             std::uint64_t flowAnchorGeneration,
                                             const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                             double radiusMeters, const engine::surfaceExplorer::SurfaceRelief& relief,
                                             const engine::surfaceExplorer::PlanetarySurfaceRelief* planetary,
                                             const engine::surfaceExplorer::LocalSurfaceFlowSnapshot& localFlow,
                                             core::WorkQueue* workQueue);

} // namespace derivean::render::world
