#pragma once

#include "planet-run/schema/Snapshot.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceExplorer {

// Unified authoritative surface relief snapshot extracted directly from committed 2D PlanetColumns.
// Shared zero-copy across orbital maps, cube-face LOD tiles, point datum queries, and 3D SurfaceRelief.
struct AuthoritativeCrustalReliefData {
    PlanetarySurfaceRelief relief{};
    bool hasAnyPartialMelt = false;
};

[[nodiscard]] AuthoritativeCrustalReliefData buildAuthoritativeCrustalReliefData(const planetRun::Snapshot& snapshot,
                                                                                 core::WorkQueue* workQueue = nullptr,
                                                                                 bool buildImpactSpatialIndex = true);

[[nodiscard]] std::shared_ptr<const AuthoritativeCrustalReliefData> acquireAuthoritativeCrustalReliefData(
    const planetRun::Snapshot& snapshot, core::WorkQueue* workQueue = nullptr, bool requireImpactSpatialIndex = true);

} // namespace derivean::engine::surfaceExplorer
