#include "crustal-impacts/fn/GardenedRegolithInternal.hpp"

#include "crustal-impacts/fn/ImpactCraterScaling.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::crustalImpacts::detail {
namespace {

[[nodiscard]] double quinticInterpolationWeight(double fraction) noexcept {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

[[nodiscard]] double hashLatticeCornerSigned(std::int64_t gridX, std::int64_t gridY, std::int64_t gridZ,
                                             std::uint64_t seed) noexcept {
    const std::uint64_t mixed = seed ^ (static_cast<std::uint64_t>(gridX) * 0x9E3779B97F4A7C15ULL) ^
                                (static_cast<std::uint64_t>(gridY) * 0xBF58476D1CE4E5B9ULL) ^
                                (static_cast<std::uint64_t>(gridZ) * 0x94D049BB133111EBULL);
    return 2.0 * hashToUnitOpenClosedDouble(advanceDeterministicImpactHash(mixed)) - 1.0;
}

// Globally C^2-smooth, isotropic, zero-mean 3D quintic value noise on the planetary sphere (zero polar/face seams),
// with a 1-entry pure-function thread-local lattice cache per octave slot (bit-exact across threads and replay).
template <std::size_t octaveSlot>
[[nodiscard]] double evaluateThreeDimensionalQuinticNoiseCached(double coordinateX, double coordinateY,
                                                                double coordinateZ, std::uint64_t seed) noexcept {
    struct QuinticLatticeCacheEntry {
        std::uint64_t seed = 0U;
        std::int64_t baseX = 0;
        std::int64_t baseY = 0;
        std::int64_t baseZ = 0;
        std::array<double, 8U> cornerValues{};
        bool valid = false;
    };

    const double floorX = std::floor(coordinateX);
    const double floorY = std::floor(coordinateY);
    const double floorZ = std::floor(coordinateZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double weightX = quinticInterpolationWeight(coordinateX - floorX);
    const double weightY = quinticInterpolationWeight(coordinateY - floorY);
    const double weightZ = quinticInterpolationWeight(coordinateZ - floorZ);

    thread_local QuinticLatticeCacheEntry cache{};
    if (!cache.valid || cache.seed != seed || cache.baseX != baseX || cache.baseY != baseY || cache.baseZ != baseZ) {
        cache.seed = seed;
        cache.baseX = baseX;
        cache.baseY = baseY;
        cache.baseZ = baseZ;
        cache.cornerValues = {
            hashLatticeCornerSigned(baseX, baseY, baseZ, seed),
            hashLatticeCornerSigned(baseX + 1, baseY, baseZ, seed),
            hashLatticeCornerSigned(baseX, baseY + 1, baseZ, seed),
            hashLatticeCornerSigned(baseX + 1, baseY + 1, baseZ, seed),
            hashLatticeCornerSigned(baseX, baseY, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX + 1, baseY, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX, baseY + 1, baseZ + 1, seed),
            hashLatticeCornerSigned(baseX + 1, baseY + 1, baseZ + 1, seed),
        };
        cache.valid = true;
    }

    const auto& corners = cache.cornerValues;
    const double lowYLowZ = corners[0U] + weightX * (corners[1U] - corners[0U]);
    const double highYLowZ = corners[2U] + weightX * (corners[3U] - corners[2U]);
    const double lowZ = lowYLowZ + weightY * (highYLowZ - lowYLowZ);
    const double lowYHighZ = corners[4U] + weightX * (corners[5U] - corners[4U]);
    const double highYHighZ = corners[6U] + weightX * (corners[7U] - corners[6U]);
    const double highZ = lowYHighZ + weightY * (highYHighZ - lowYHighZ);
    return lowZ + weightZ * (highZ - lowZ);
}

} // namespace

GardenedRegolithEvaluation evaluateGardenedRegolithChurnNoise(const core::Vector3Double& materialDirection,
                                                              double planetRadiusMeters, std::uint64_t generationSeed,
                                                              bool elevationOnly) noexcept {
    const double worldX = materialDirection.coordinateX * planetRadiusMeters;
    const double worldY = materialDirection.coordinateY * planetRadiusMeters;
    const double worldZ = materialDirection.coordinateZ * planetRadiusMeters;

    const double broadChurn = evaluateThreeDimensionalQuinticNoiseCached<0U>(
        worldX * (1.0 / 38.0), worldY * (1.0 / 38.0), worldZ * (1.0 / 38.0), generationSeed);
    const double mediumChurn = evaluateThreeDimensionalQuinticNoiseCached<1U>(
        worldX * (1.0 / 13.5), worldY * (1.0 / 13.5), worldZ * (1.0 / 13.5), generationSeed ^ 0x9E3779B97F4A7C15ULL);
    const double fineChurn = evaluateThreeDimensionalQuinticNoiseCached<2U>(
        worldX * (1.0 / 4.8), worldY * (1.0 / 4.8), worldZ * (1.0 / 4.8), generationSeed ^ 0xBF58476D1CE4E5B9ULL);
    GardenedRegolithEvaluation unitEvaluation{};
    unitEvaluation.elevationDeltaMeters = 0.50 * broadChurn + 0.24 * mediumChurn + 0.10 * fineChurn;
    if (!elevationOnly) {
        unitEvaluation.roughnessVariation = 0.65 * broadChurn + 0.35 * mediumChurn;
    }
    return unitEvaluation;
}

} // namespace derivean::simulation::crustalImpacts::detail
