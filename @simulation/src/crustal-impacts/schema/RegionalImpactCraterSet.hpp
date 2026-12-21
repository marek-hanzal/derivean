#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/PreparedRegionalCrater.hpp"
#include "crustal-impacts/schema/RegionalCraterBoundingSphere.hpp"

#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::crustalImpacts {

// Chunk- or tile-hoisted superset of overlapping prepared macro and mesoscale craters preserving exact parity with
// per-point evaluateImpactCraterCatalogAtDirection while eliminating redundant per-vertex catalog searches.
struct RegionalImpactCraterSet {
    double planetRadiusMeters = 0.0;
    double gravityMetersPerSecondSquared = earthReferenceSurfaceGravityMetersPerSecondSquared;
    std::uint32_t hoistedEndBandIndex = 0U;
    std::uint32_t homogeneousCellIndex = std::numeric_limits<std::uint32_t>::max();
    std::vector<RegionalCraterBoundingSphere> macroBounds;
    std::vector<PreparedRegionalCrater> macroCraters;
    std::vector<RegionalCraterBoundingSphere> mesoscaleBounds;
    std::vector<PreparedRegionalCrater> mesoscaleCraters;
    bool homogeneousOneRing = false;
    bool valid = false;
};

} // namespace derivean::simulation::crustalImpacts
