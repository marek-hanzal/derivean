#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <glm/vec3.hpp>

namespace derivean::engine::stratifiedContinuum {

// Ensures the planet-anchored StratifiedMatterVolumeTile covering observerDirectionUnit is compiled and resident on
// relief->stratifiedContinuumCache whenever authoritative regional stratigraphy is active. Fast-paths O(1) when the
// covering key (or an explicitly registered tile covering observerDirectionUnit) is already resident, and returns true
// only when this call newly changed the cache mutationRevision().
[[nodiscard]] bool ensureNearFieldStratifiedMatterVolumeTiles(const surfaceExplorer::SurfaceRelief* relief,
                                                              const glm::dvec3& observerDirectionUnit,
                                                              double planetRadiusMeters,
                                                              core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::stratifiedContinuum
