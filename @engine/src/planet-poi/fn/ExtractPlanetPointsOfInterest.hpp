#pragma once

#include "planet-poi/schema/PlanetPointOfInterestCatalog.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>

namespace derivean::engine::planetPointOfInterest {

[[nodiscard]] PlanetPointOfInterestCatalog extractPlanetPointsOfInterest(const planetRun::Snapshot& snapshot,
                                                                         std::uint64_t planetSeed = 0U);

} // namespace derivean::engine::planetPointOfInterest
