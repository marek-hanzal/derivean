#pragma once

#include "surface-relief/schema/SurfaceRelief.hpp"

#include <cstddef>
#include <glm/vec3.hpp>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum {

// Ensures the planet-anchored StratifiedMatterVolumeTile covering observerDirectionUnit is compiled and resident on
// relief->stratifiedContinuumCache whenever authoritative regional stratigraphy is active. Fast-paths O(1) when the
// covering key (or an explicitly registered tile covering observerDirectionUnit) is already resident, supports bounding
// newly compiled tiles per call for progressive streaming, and returns true only when mutationRevision() changed.
[[nodiscard]] bool ensureNearFieldStratifiedMatterVolumeTiles(const surfaceExplorer::SurfaceRelief* relief,
                                                              const glm::dvec3& observerDirectionUnit,
                                                              double planetRadiusMeters,
                                                              core::WorkQueue* workQueue = nullptr,
                                                              std::size_t maximumNewTilesToCompile = 5U,
                                                              bool* hasRemainingUncompiledTilesOut = nullptr);

} // namespace derivean::engine::stratifiedContinuum
