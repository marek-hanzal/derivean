#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>

namespace derivean::engine::terrainArchetypes::detail {

// Exact 64-bit Weyl-multiplied SplitMix64 lattice hash, 3D vector noise, and Euclidean bisector Voronoi primitives
// mirrored bit-for-bit in UnifiedArchetypeMagmaLattice.slang so Band A Dual Contouring crust ledges align to the
// millimeter with GPU shading across Band A, Band B, and Band C.
inline constexpr std::uint64_t moltenCrustLargeShieldSeedSalt = 0x4D4F4C54454E30ULL;
inline constexpr std::uint64_t moltenCrustPrimarySeedSalt = 0x4D4F4C54454E31ULL;
inline constexpr std::uint64_t moltenCrustSecondarySeedSalt = 0x4D4F4C54454E32ULL;
inline constexpr std::uint64_t moltenCrustWarpSeedSalt = 0x4D4F4C54454E5731ULL;
inline constexpr std::uint64_t moltenCrustRoughnessSeedSalt = 0x4D4F4C54454E5231ULL;
inline constexpr std::uint64_t moltenCrustMacroConvectionSeedSalt = 0x4D4F4C54454E4331ULL;
inline constexpr std::uint64_t moltenCrustMesoConvectionSeedSalt = 0x4D4F4C54454E4332ULL;
inline constexpr std::uint64_t moltenCrustMegaConvectionSeedSalt = 0x4D4F4C54454E4333ULL;

struct MoltenCrustVoronoiCellHit {
    double edgeDistanceMeters = 0.0;
    std::uint64_t cellHash = 0U;
    core::Vector3Double localCellOffsetMeters{0.0, 0.0, 0.0};
    core::Vector3Double wallDirectionWorldUnit{1.0, 0.0, 0.0};
};

[[nodiscard]] inline std::uint64_t hashMoltenCrustLattice(std::int64_t latticeX, std::int64_t latticeY,
                                                          std::int64_t latticeZ, std::uint64_t seed) noexcept {
    const std::uint64_t mixedX = static_cast<std::uint64_t>(latticeX) * 0x9E3779B97F4A7C15ULL;
    const std::uint64_t mixedY = static_cast<std::uint64_t>(latticeY) * 0xBF58476D1CE4E5B9ULL;
    const std::uint64_t mixedZ = static_cast<std::uint64_t>(latticeZ) * 0x94D049BB133111EBULL;
    return mixSplitMix64Bits(seed ^ mixedX ^ mixedY ^ mixedZ);
}

[[nodiscard]] inline core::Vector3Double convertMoltenHashToSignedTriple(std::uint64_t bits) noexcept {
    constexpr double inverseChannel = 2.0 / 2097151.0;
    const std::uint64_t channelZero = bits & 0x1FFFFFULL;
    const std::uint64_t channelOne = (bits >> 21U) & 0x1FFFFFULL;
    const std::uint64_t channelTwo = (bits >> 42U) & 0x1FFFFFULL;
    return core::Vector3Double{
        static_cast<double>(channelZero) * inverseChannel - 1.0,
        static_cast<double>(channelOne) * inverseChannel - 1.0,
        static_cast<double>(channelTwo) * inverseChannel - 1.0,
    };
}

[[nodiscard]] inline double convertMoltenHashToTop24UnitDouble(std::uint64_t bits) noexcept {
    return static_cast<double>(bits >> 40U) * (1.0 / 16777216.0);
}

[[nodiscard]] inline core::Vector3Double evaluateMoltenCrustVectorNoiseThreeDimensional(
    const core::Vector3Double& positionMeters, double periodMeters, std::uint64_t seed) noexcept {
    if (!(periodMeters > 0.0) || !core::finitePosition(positionMeters)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }
    const double scaledX = positionMeters.coordinateX / periodMeters;
    const double scaledY = positionMeters.coordinateY / periodMeters;
    const double scaledZ = positionMeters.coordinateZ / periodMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseZ = static_cast<std::int64_t>(floorZ);
    const double smoothX = evaluateHermiteSmoothStep(0.0, 1.0, scaledX - floorX);
    const double smoothY = evaluateHermiteSmoothStep(0.0, 1.0, scaledY - floorY);
    const double smoothZ = evaluateHermiteSmoothStep(0.0, 1.0, scaledZ - floorZ);

    const auto corner = [&](std::int64_t offsetX, std::int64_t offsetY, std::int64_t offsetZ) noexcept {
        return convertMoltenHashToSignedTriple(
            hashMoltenCrustLattice(baseX + offsetX, baseY + offsetY, baseZ + offsetZ, seed));
    };
    const auto blendVectors = [](const core::Vector3Double& first, const core::Vector3Double& second,
                                 double weight) noexcept {
        return core::Vector3Double{
            std::lerp(first.coordinateX, second.coordinateX, weight),
            std::lerp(first.coordinateY, second.coordinateY, weight),
            std::lerp(first.coordinateZ, second.coordinateZ, weight),
        };
    };

    const core::Vector3Double blend00 = blendVectors(corner(0, 0, 0), corner(1, 0, 0), smoothX);
    const core::Vector3Double blend10 = blendVectors(corner(0, 1, 0), corner(1, 1, 0), smoothX);
    const core::Vector3Double blend01 = blendVectors(corner(0, 0, 1), corner(1, 0, 1), smoothX);
    const core::Vector3Double blend11 = blendVectors(corner(0, 1, 1), corner(1, 1, 1), smoothX);
    return blendVectors(blendVectors(blend00, blend10, smoothY), blendVectors(blend01, blend11, smoothY), smoothZ);
}

[[nodiscard]] inline MoltenCrustVoronoiCellHit evaluateMoltenCrustVoronoiCell(const core::Vector3Double& positionMeters,
                                                                              double cellScaleMeters,
                                                                              std::uint64_t seed) noexcept {
    if (!(cellScaleMeters > 0.0) || !core::finitePosition(positionMeters)) {
        return MoltenCrustVoronoiCellHit{.edgeDistanceMeters = 0.5 * cellScaleMeters, .cellHash = seed};
    }
    const double scaledX = positionMeters.coordinateX / cellScaleMeters;
    const double scaledY = positionMeters.coordinateY / cellScaleMeters;
    const double scaledZ = positionMeters.coordinateZ / cellScaleMeters;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const std::int64_t baseCellX = static_cast<std::int64_t>(floorX);
    const std::int64_t baseCellY = static_cast<std::int64_t>(floorY);
    const std::int64_t baseCellZ = static_cast<std::int64_t>(floorZ);
    const double localX = scaledX - floorX;
    const double localY = scaledY - floorY;
    const double localZ = scaledZ - floorZ;

    double bestSquaredDistance = std::numeric_limits<double>::infinity();
    double secondSquaredDistance = std::numeric_limits<double>::infinity();
    core::Vector3Double bestOffset{0.0, 0.0, 0.0};
    core::Vector3Double secondOffset{1.0, 0.0, 0.0};
    std::uint64_t bestCellHash = seed;

    for (std::int64_t offsetZ = -1; offsetZ <= 1; ++offsetZ) {
        for (std::int64_t offsetY = -1; offsetY <= 1; ++offsetY) {
            for (std::int64_t offsetX = -1; offsetX <= 1; ++offsetX) {
                const std::uint64_t cellHash =
                    hashMoltenCrustLattice(baseCellX + offsetX, baseCellY + offsetY, baseCellZ + offsetZ, seed);
                const core::Vector3Double jitter = convertMoltenHashToSignedTriple(cellHash);
                const double deltaX = static_cast<double>(offsetX) + 0.50 + 0.36 * jitter.coordinateX - localX;
                const double deltaY = static_cast<double>(offsetY) + 0.50 + 0.36 * jitter.coordinateY - localY;
                const double deltaZ = static_cast<double>(offsetZ) + 0.50 + 0.36 * jitter.coordinateZ - localZ;
                const double squaredDistance = deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ;
                if (squaredDistance < bestSquaredDistance) {
                    secondSquaredDistance = bestSquaredDistance;
                    secondOffset = bestOffset;
                    bestSquaredDistance = squaredDistance;
                    bestOffset = core::Vector3Double{deltaX, deltaY, deltaZ};
                    bestCellHash = cellHash;
                } else if (squaredDistance < secondSquaredDistance) {
                    secondSquaredDistance = squaredDistance;
                    secondOffset = core::Vector3Double{deltaX, deltaY, deltaZ};
                }
            }
        }
    }

    const core::Vector3Double separation{
        secondOffset.coordinateX - bestOffset.coordinateX,
        secondOffset.coordinateY - bestOffset.coordinateY,
        secondOffset.coordinateZ - bestOffset.coordinateZ,
    };
    const double separationLength = core::computeVectorLength(separation);
    double normalizedEdgeDistance = 0.0;
    core::Vector3Double wallDirectionWorldUnit{1.0, 0.0, 0.0};
    if (separationLength > 1.0e-8) {
        const double inverseSeparation = 1.0 / separationLength;
        wallDirectionWorldUnit = core::Vector3Double{
            separation.coordinateX * inverseSeparation,
            separation.coordinateY * inverseSeparation,
            separation.coordinateZ * inverseSeparation,
        };
        const double midpointX = 0.5 * (bestOffset.coordinateX + secondOffset.coordinateX);
        const double midpointY = 0.5 * (bestOffset.coordinateY + secondOffset.coordinateY);
        const double midpointZ = 0.5 * (bestOffset.coordinateZ + secondOffset.coordinateZ);
        normalizedEdgeDistance = std::max(0.0, midpointX * wallDirectionWorldUnit.coordinateX +
                                                   midpointY * wallDirectionWorldUnit.coordinateY +
                                                   midpointZ * wallDirectionWorldUnit.coordinateZ);
    }
    return MoltenCrustVoronoiCellHit{
        .edgeDistanceMeters = normalizedEdgeDistance * cellScaleMeters,
        .cellHash = bestCellHash,
        .localCellOffsetMeters =
            core::Vector3Double{
                -bestOffset.coordinateX * cellScaleMeters,
                -bestOffset.coordinateY * cellScaleMeters,
                -bestOffset.coordinateZ * cellScaleMeters,
            },
        .wallDirectionWorldUnit = wallDirectionWorldUnit,
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
