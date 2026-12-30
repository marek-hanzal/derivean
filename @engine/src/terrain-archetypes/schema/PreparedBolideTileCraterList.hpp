#pragma once

#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes {

// Structure-of-Arrays tile-hoisted Worley crater candidate list across the 5 bolide impact tiers so Google Highway
// SIMD chord culling rejects non-overlapping craters in 2/4-wide chunks before touching cold crater payloads.
struct PreparedBolideTileCraterList {
    static constexpr std::size_t tierCount = 5U;
    static constexpr std::size_t maximumCratersPerTier = 64U;

    struct CraterPayload {
        double nominalRimRadiusMeters = 0.0;
        double craterAgeFraction = 0.0;
        double coneFlankStrength = 0.0;
        double centerBasinNoise = 0.0;
        double centerRilleMask = 0.0;
        double centerHummockNoise = 0.0;
        std::uint64_t craterSeed = 0U;
    };

    struct TierBucket {
        alignas(32) std::array<double, maximumCratersPerTier> centerUnitX{};
        alignas(32) std::array<double, maximumCratersPerTier> centerUnitY{};
        alignas(32) std::array<double, maximumCratersPerTier> centerUnitZ{};
        alignas(32) std::array<double, maximumCratersPerTier> influenceChordSquared{};
        std::array<CraterPayload, maximumCratersPerTier> payloads{};
        std::size_t craterCount = 0U;
        bool prepared = false;
    };

    std::array<TierBucket, tierCount> tiers{};
    double planetRadiusMeters = 0.0;
    std::uint64_t planetSeed = 0U;
    bool valid = false;
};

} // namespace derivean::engine::terrainArchetypes
