#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Tile-hoisted Worley crater candidate list across the 5 bolide impact tiers so per-vertex evaluation skips
// redundant 3x3x3 cell hashing, cluster noise, and Tier-0 center-plain noise inside a tile's bounding sphere.
struct PreparedBolideTileCraterList {
    static constexpr std::size_t tierCount = 5U;
    static constexpr std::size_t maximumCratersPerTier = 64U;

    struct CraterEntry {
        core::Vector3Double centerUnit{};
        double nominalRimRadiusMeters = 0.0;
        double influenceChordSquared = 0.0;
        double craterAgeFraction = 0.0;
        double coneFlankStrength = 0.0;
        double centerBasinNoise = 0.0;
        double centerRilleMask = 0.0;
        double centerHummockNoise = 0.0;
        std::uint64_t craterSeed = 0U;
    };

    struct TierBucket {
        std::array<CraterEntry, maximumCratersPerTier> craters{};
        std::size_t craterCount = 0U;
        bool prepared = false;
    };

    std::array<TierBucket, tierCount> tiers{};
    double planetRadiusMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    bool valid = false;
};

} // namespace derivean::engine::terrainArchetypes
