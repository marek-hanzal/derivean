#include "surface-flow-patch/fn/EvaluateConvectivePlateField.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::surfaceFlowPatch {
namespace {

[[nodiscard]] std::uint64_t advancePlateSplitMix64(std::uint64_t state) noexcept {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27U)) * 0x94D049BB133111EBULL;
    return state ^ (state >> 31U);
}

[[nodiscard]] std::uint64_t hashLatticeCoordinates3D(std::int64_t cellX, std::int64_t cellY, std::int64_t cellZ,
                                                     std::uint64_t seed) noexcept {
    const std::uint64_t mixed = seed ^ (static_cast<std::uint64_t>(cellX) * 0x9E3779B97F4A7C15ULL) ^
                                (static_cast<std::uint64_t>(cellY) * 0xBF58476D1CE4E5B9ULL) ^
                                (static_cast<std::uint64_t>(cellZ) * 0x94D049BB133111EBULL);
    return advancePlateSplitMix64(mixed);
}

[[nodiscard]] double hashBitsToUnitDouble(std::uint64_t bits) noexcept {
    return static_cast<double>(bits >> 11U) * (1.0 / 9007199254740992.0);
}

[[nodiscard]] double smoothstepScalar(double edgeStart, double edgeEnd, double value) noexcept {
    if (!(edgeEnd > edgeStart)) {
        return value >= edgeEnd ? 1.0 : 0.0;
    }
    const double normalized = std::clamp((value - edgeStart) / (edgeEnd - edgeStart), 0.0, 1.0);
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

[[nodiscard]] double quinticFade(double fraction) noexcept {
    return fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
}

// Smooth C^2 non-periodic 3D value noise in [0, 1] built strictly from SplitMix64 integer lattice hashes.
[[nodiscard]] double sampleNonPeriodicValueNoise3D(glm::dvec3 coordinate, std::uint64_t seed) noexcept {
    const double floorX = std::floor(coordinate.x);
    const double floorY = std::floor(coordinate.y);
    const double floorZ = std::floor(coordinate.z);
    const auto baseX = static_cast<std::int64_t>(floorX);
    const auto baseY = static_cast<std::int64_t>(floorY);
    const auto baseZ = static_cast<std::int64_t>(floorZ);
    const double fadeX = quinticFade(coordinate.x - floorX);
    const double fadeY = quinticFade(coordinate.y - floorY);
    const double fadeZ = quinticFade(coordinate.z - floorZ);

    const auto cornerValue = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return hashBitsToUnitDouble(hashLatticeCoordinates3D(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed));
    };

    const double lowerFront = cornerValue(0, 0, 0) + fadeX * (cornerValue(1, 0, 0) - cornerValue(0, 0, 0));
    const double upperFront = cornerValue(0, 1, 0) + fadeX * (cornerValue(1, 1, 0) - cornerValue(0, 1, 0));
    const double lowerBack = cornerValue(0, 0, 1) + fadeX * (cornerValue(1, 0, 1) - cornerValue(0, 0, 1));
    const double upperBack = cornerValue(0, 1, 1) + fadeX * (cornerValue(1, 1, 1) - cornerValue(0, 1, 1));
    const double frontInterpolated = lowerFront + fadeY * (upperFront - lowerFront);
    const double backInterpolated = lowerBack + fadeY * (upperBack - lowerBack);
    return frontInterpolated + fadeZ * (backInterpolated - frontInterpolated);
}

// Strictly non-periodic multi-octave 3D hash-based domain warp (|grad warp| < 0.65 < 1.0, zero coordinate folding)
// bending polygonal Voronoi borders into organic meandering magma-ocean rifts with zero repeating wallpaper.
[[nodiscard]] glm::dvec3 warpNonPeriodicWorldPositionMeters(glm::dvec3 worldPositionMeters) noexcept {
    constexpr double primaryScaleMeters = 59.0;
    constexpr double secondaryScaleMeters = 23.0;
    const glm::dvec3 primaryCoordinate = worldPositionMeters / primaryScaleMeters;
    const glm::dvec3 secondaryCoordinate = worldPositionMeters / secondaryScaleMeters;

    const double primaryX = 2.0 * sampleNonPeriodicValueNoise3D(primaryCoordinate, 0x243F6A8885A308D3ULL) - 1.0;
    const double primaryY = 2.0 * sampleNonPeriodicValueNoise3D(primaryCoordinate, 0x13198A2E03707344ULL) - 1.0;
    const double primaryZ = 2.0 * sampleNonPeriodicValueNoise3D(primaryCoordinate, 0xA4093822299F31D0ULL) - 1.0;
    const double secondaryX = 2.0 * sampleNonPeriodicValueNoise3D(secondaryCoordinate, 0x082EFA98EC4E6C89ULL) - 1.0;
    const double secondaryY = 2.0 * sampleNonPeriodicValueNoise3D(secondaryCoordinate, 0x452821E638D01377ULL) - 1.0;
    const double secondaryZ = 2.0 * sampleNonPeriodicValueNoise3D(secondaryCoordinate, 0xBE5466CF34E90C6CULL) - 1.0;

    return worldPositionMeters + glm::dvec3{
                                     6.2 * primaryX + 1.8 * secondaryX,
                                     6.2 * primaryY + 1.8 * secondaryY,
                                     6.2 * primaryZ + 1.8 * secondaryZ,
                                 };
}

struct VoronoiRiftEvaluation {
    double minimumSurfaceBorderDistanceMeters = 1.0e9;
    double borderTangentWeight = 0.0;
    std::uint64_t closestPlateHash = 0U;
};

// Evaluates exact tangent-corrected 3D Voronoi F1/bisector surface distance [m] and closest plate hash.
[[nodiscard]] VoronoiRiftEvaluation evaluateVoronoiBisectorLayer(glm::dvec3 warpedPositionMeters,
                                                                 glm::dvec3 unitDirection, double cellScaleMeters,
                                                                 std::uint64_t layerSeed) noexcept {
    const glm::dvec3 scaledPosition = warpedPositionMeters / cellScaleMeters;
    const auto baseCellX = static_cast<std::int64_t>(std::floor(scaledPosition.x));
    const auto baseCellY = static_cast<std::int64_t>(std::floor(scaledPosition.y));
    const auto baseCellZ = static_cast<std::int64_t>(std::floor(scaledPosition.z));

    std::array<glm::dvec3, 27U> neighborSitePositionsMeters{};
    std::array<std::uint64_t, 27U> neighborPlateHashes{};
    std::size_t closestIndex = 0U;
    double closestSquaredDistance = std::numeric_limits<double>::max();

    std::size_t slotIndex = 0U;
    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        const std::int64_t cellZ = baseCellZ + offsetZ;
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            const std::int64_t cellY = baseCellY + offsetY;
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::int64_t cellX = baseCellX + offsetX;
                const std::uint64_t hashX = hashLatticeCoordinates3D(cellX, cellY, cellZ, layerSeed);
                const std::uint64_t hashY = advancePlateSplitMix64(hashX);
                const std::uint64_t hashZ = advancePlateSplitMix64(hashY);
                const glm::dvec3 siteMeters{
                    (static_cast<double>(cellX) + 0.14 + 0.72 * hashBitsToUnitDouble(hashX)) * cellScaleMeters,
                    (static_cast<double>(cellY) + 0.14 + 0.72 * hashBitsToUnitDouble(hashY)) * cellScaleMeters,
                    (static_cast<double>(cellZ) + 0.14 + 0.72 * hashBitsToUnitDouble(hashZ)) * cellScaleMeters,
                };
                neighborSitePositionsMeters[slotIndex] = siteMeters;
                neighborPlateHashes[slotIndex] = hashX;
                const glm::dvec3 offset = siteMeters - warpedPositionMeters;
                const double distanceSquared = glm::dot(offset, offset);
                if (distanceSquared < closestSquaredDistance) {
                    closestSquaredDistance = distanceSquared;
                    closestIndex = slotIndex;
                }
                ++slotIndex;
            }
        }
    }

    const glm::dvec3 closestSiteMeters = neighborSitePositionsMeters[closestIndex];
    VoronoiRiftEvaluation evaluation{};
    evaluation.closestPlateHash = neighborPlateHashes[closestIndex];

    for (std::size_t candidateIndex = 0U; candidateIndex < 27U; ++candidateIndex) {
        if (candidateIndex == closestIndex) {
            continue;
        }
        const glm::dvec3 chordVector = neighborSitePositionsMeters[candidateIndex] - closestSiteMeters;
        const double chordLengthMeters = glm::length(chordVector);
        if (!(chordLengthMeters > 1.0e-6)) {
            continue;
        }
        const glm::dvec3 bisectorNormal = chordVector / chordLengthMeters;
        const double radialProjection = glm::dot(bisectorNormal, unitDirection);
        const double tangentSlope = std::sqrt(std::max(0.0, 1.0 - radialProjection * radialProjection));
        if (!(tangentSlope > 0.18)) {
            continue;
        }
        const glm::dvec3 bisectorMidpoint = 0.5 * (closestSiteMeters + neighborSitePositionsMeters[candidateIndex]);
        const double perpendicularDistanceMeters =
            std::max(0.0, glm::dot(bisectorMidpoint - warpedPositionMeters, bisectorNormal));
        // Project 3D bisector distance onto the sphere tangent plane so oblique polygon walls keep crisp physical
        // width.
        const double surfaceBorderDistanceMeters = perpendicularDistanceMeters / std::max(0.35, tangentSlope);
        if (surfaceBorderDistanceMeters < evaluation.minimumSurfaceBorderDistanceMeters) {
            evaluation.minimumSurfaceBorderDistanceMeters = surfaceBorderDistanceMeters;
            evaluation.borderTangentWeight = smoothstepScalar(0.18, 0.45, tangentSlope);
        }
    }
    return evaluation;
}

} // namespace

ConvectivePlateSample evaluateWorldConvectivePlateField(glm::dvec3 unitDirection, double planetRadiusMeters) noexcept {
    if (!std::isfinite(planetRadiusMeters) || !(planetRadiusMeters > 0.0)) {
        return {};
    }
    const glm::dvec3 worldPositionMeters = unitDirection * planetRadiusMeters;
    const glm::dvec3 warpedPositionMeters = warpNonPeriodicWorldPositionMeters(worldPositionMeters);

    const double strikeModulation = sampleNonPeriodicValueNoise3D(worldPositionMeters / 19.0, 0xC0AC29B7C97C50DDULL);
    const double primaryHalfWidthMeters = 1.60 + 0.90 * strikeModulation;
    const VoronoiRiftEvaluation primaryLayer =
        evaluateVoronoiBisectorLayer(warpedPositionMeters, unitDirection, 62.0, 0x517CC1B727220A95ULL);
    const double primaryRiftWeight =
        (1.0 - smoothstepScalar(0.28, primaryHalfWidthMeters, primaryLayer.minimumSurfaceBorderDistanceMeters)) *
        primaryLayer.borderTangentWeight;

    // Sparse intermittent secondary branching fractures breaking up large basaltic rafts organically.
    const double secondaryGate = smoothstepScalar(0.54, 0.86, strikeModulation);
    double secondaryRiftWeight = 0.0;
    if (secondaryGate > 1.0e-4) {
        const VoronoiRiftEvaluation secondaryLayer =
            evaluateVoronoiBisectorLayer(warpedPositionMeters, unitDirection, 34.0, 0x9FB21C651E98DF25ULL);
        secondaryRiftWeight = (1.0 - smoothstepScalar(0.18, 1.35, secondaryLayer.minimumSurfaceBorderDistanceMeters)) *
                              secondaryLayer.borderTangentWeight * (0.58 * secondaryGate);
    }

    const double combinedRiftWeight = std::clamp(std::max(primaryRiftWeight, secondaryRiftWeight), 0.0, 1.0);
    const double plateVariationUnit = hashBitsToUnitDouble(advancePlateSplitMix64(primaryLayer.closestPlateHash));
    const double criticalFactor = std::clamp(0.78 + 0.56 * plateVariationUnit, 0.78, 1.34);
    return ConvectivePlateSample{
        .riftWeight = static_cast<float>(combinedRiftWeight),
        .criticalCrustFactor = static_cast<float>(criticalFactor),
    };
}

} // namespace derivean::engine::surfaceFlowPatch
