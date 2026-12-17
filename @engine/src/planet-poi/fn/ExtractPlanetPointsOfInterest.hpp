#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <functional>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPointOfInterest {

[[nodiscard]] PlanetPointOfInterestCatalog extractPlanetPointsOfInterest(
    const planetRun::Snapshot& snapshot, std::uint64_t planetSeed = 0U,
    bool refineTopographicElevationsWithRegionalCascade = true, core::WorkQueue* workQueue = nullptr,
    const std::function<bool()>& shouldCancelRefinement = {});

} // namespace derivean::engine::planetPointOfInterest
