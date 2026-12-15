#pragma once

#include "planet-poi/schema/PlanetPointOfInterest.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::planetPointOfInterest {

struct PlanetPointOfInterestCatalog {
    std::uint64_t runIdentity = 0U;
    std::uint64_t matterRevision = 0U;
    std::vector<PlanetPointOfInterest> pointsOfInterest;
};

} // namespace derivean::engine::planetPointOfInterest
