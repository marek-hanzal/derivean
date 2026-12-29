#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactCatalog.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

inline constexpr std::size_t maximumBolideOverlapsPerTier = 4U;

struct SampledBolideCraterCell {
    core::Vector3Double centerUnit{};
    double nominalRimRadiusMeters = 0.0;
    double craterAgeFraction = 0.0;
    double coneFlankStrength = 0.0;
    std::uint64_t craterSeed = 0U;
    bool valid = false;
};

[[nodiscard]] inline SampledBolideCraterCell trySampleBolideCraterCell(std::int64_t cellX, std::int64_t cellY,
                                                                       std::int64_t cellZ, std::size_t tierIndex,
                                                                       const BolideCraterTierSpecification& tier,
                                                                       double planetRadiusMeters,
                                                                       std::uint64_t planetSeed, std::uint64_t tierSeed,
                                                                       double maximumShellBandMeters) noexcept {
    const double cellScaleMeters = tier.cellScaleMeters;
    const std::uint64_t hashZero = hashLatticeCoordinates(cellX, cellY, cellZ, tierSeed);
    const std::uint64_t hashOne = mixSplitMix64Bits(hashZero ^ 0x517CC1B727220A95ULL);
    const std::uint64_t hashTwo = mixSplitMix64Bits(hashOne ^ 0x2545F4914F6CDD1DULL);
    const core::Vector3Double rawPointMeters{
        (static_cast<double>(cellX) + 0.14 + 0.72 * convertBitsToUnitDouble(hashZero)) * cellScaleMeters,
        (static_cast<double>(cellY) + 0.14 + 0.72 * convertBitsToUnitDouble(hashOne)) * cellScaleMeters,
        (static_cast<double>(cellZ) + 0.14 + 0.72 * convertBitsToUnitDouble(hashTwo)) * cellScaleMeters,
    };
    const double rawRadiusMeters = core::computeVectorLength(rawPointMeters);
    if (std::abs(rawRadiusMeters - planetRadiusMeters) > maximumShellBandMeters) {
        return {};
    }

    // Cell-invariant secondary clustering evaluated strictly at rawPointMeters (zero boundary pops).
    double cellOccupancy = tier.occupancyProbability;
    if (tierIndex >= 3U) {
        const double clusterSignal = evaluateHermiteSmoothStep(
            -0.12, 0.55,
            evaluateSmoothLatticeNoiseSigned(rawPointMeters, cellScaleMeters * 4.5, planetSeed ^ 0x434C55535431ULL));
        cellOccupancy = std::clamp(tier.occupancyProbability * (0.40 + 1.35 * clusterSignal), 0.10, 0.75);
    }
    const std::uint64_t hashProperty = mixSplitMix64Bits(hashTwo ^ 0x9E3779B97F4A7C15ULL);
    if (convertBitsToUnitDouble(hashProperty) > cellOccupancy) {
        return {};
    }

    const std::uint64_t hashRadius = mixSplitMix64Bits(hashProperty ^ 0xBF58476D1CE4E5B9ULL);
    const std::uint64_t hashAge = mixSplitMix64Bits(hashRadius ^ 0x94D049BB133111EBULL);
    const std::uint64_t hashCone = mixSplitMix64Bits(hashAge ^ 0x369DEA0F31A53F85ULL);
    const double nominalRimRadiusMeters =
        std::lerp(tier.minimumRimRadiusMeters, tier.maximumRimRadiusMeters,
                  std::pow(convertBitsToUnitDouble(hashRadius), tier.radiusPowerExponent));
    return SampledBolideCraterCell{
        .centerUnit = core::scaleVector(rawPointMeters, 1.0 / rawRadiusMeters),
        .nominalRimRadiusMeters = nominalRimRadiusMeters,
        .craterAgeFraction = convertBitsToUnitDouble(hashAge),
        .coneFlankStrength =
            tier.maximumConeFlankStrength * evaluateHermiteSmoothStep(0.36, 0.90, convertBitsToUnitDouble(hashCone)),
        .craterSeed = hashProperty,
        .valid = true,
    };
}

[[nodiscard]] inline OverlappingBolideCraterRecord buildOverlappingBolideCraterRecord(
    const core::Vector3Double& unitDirection, const core::Vector3Double& centerUnit, double radialDistanceMeters,
    double nominalRimRadiusMeters, double craterAgeFraction, double coneFlankStrength,
    std::uint64_t craterSeed) noexcept {
    const double cosineAngle = core::computeDotProduct(unitDirection, centerUnit);
    const core::Vector3Double tangentDelta =
        core::subtractVectors(unitDirection, core::scaleVector(centerUnit, cosineAngle));
    const double tangentLength = core::computeVectorLength(tangentDelta);
    const core::Vector3Double radialTangentUnit =
        tangentLength > 1.0e-12
            ? core::scaleVector(tangentDelta, 1.0 / tangentLength)
            : sanitizeUnitDirectionVector(core::computeCrossProduct(
                  centerUnit, std::abs(centerUnit.coordinateY) < 0.85 ? core::Vector3Double{0.0, 1.0, 0.0}
                                                                      : core::Vector3Double{1.0, 0.0, 0.0}));
    return OverlappingBolideCraterRecord{
        .centerUnit = centerUnit,
        .radialTangentUnit = radialTangentUnit,
        .radialDistanceMeters = radialDistanceMeters,
        .nominalRimRadiusMeters = nominalRimRadiusMeters,
        .craterAgeFraction = craterAgeFraction,
        .coneFlankStrength = coneFlankStrength,
        .craterSeed = craterSeed,
    };
}

inline void insertOverlappingBolideCrater(
    const OverlappingBolideCraterRecord& candidate, std::size_t sourceIndex,
    std::array<OverlappingBolideCraterRecord, maximumBolideOverlapsPerTier>& overlapsInOut,
    std::array<std::size_t, maximumBolideOverlapsPerTier>& sourceIndicesInOut,
    std::size_t& overlapCountInOut) noexcept {
    if (overlapCountInOut < maximumBolideOverlapsPerTier) {
        overlapsInOut[overlapCountInOut] = candidate;
        sourceIndicesInOut[overlapCountInOut] = sourceIndex;
        ++overlapCountInOut;
        return;
    }
    std::size_t farthestSlot = 0U;
    double farthestRatio = overlapsInOut[0U].radialDistanceMeters / overlapsInOut[0U].nominalRimRadiusMeters;
    for (std::size_t slot = 1U; slot < maximumBolideOverlapsPerTier; ++slot) {
        const double ratio = overlapsInOut[slot].radialDistanceMeters / overlapsInOut[slot].nominalRimRadiusMeters;
        if (ratio > farthestRatio) {
            farthestRatio = ratio;
            farthestSlot = slot;
        }
    }
    if (candidate.radialDistanceMeters / candidate.nominalRimRadiusMeters < farthestRatio) {
        overlapsInOut[farthestSlot] = candidate;
        sourceIndicesInOut[farthestSlot] = sourceIndex;
    }
}

inline void sortOverlappingBolideCratersByAgeDescending(
    std::array<OverlappingBolideCraterRecord, maximumBolideOverlapsPerTier>& overlapsInOut,
    std::array<std::size_t, maximumBolideOverlapsPerTier>& sourceIndicesInOut, std::size_t overlapCount) noexcept {
    for (std::size_t overlapIndex = 1U; overlapIndex < overlapCount; ++overlapIndex) {
        const OverlappingBolideCraterRecord key = overlapsInOut[overlapIndex];
        const std::size_t keySourceIndex = sourceIndicesInOut[overlapIndex];
        std::size_t insertIndex = overlapIndex;
        while (insertIndex > 0U && overlapsInOut[insertIndex - 1U].craterAgeFraction < key.craterAgeFraction) {
            overlapsInOut[insertIndex] = overlapsInOut[insertIndex - 1U];
            sourceIndicesInOut[insertIndex] = sourceIndicesInOut[insertIndex - 1U];
            --insertIndex;
        }
        overlapsInOut[insertIndex] = key;
        sourceIndicesInOut[insertIndex] = keySourceIndex;
    }
}

} // namespace derivean::engine::terrainArchetypes::detail
