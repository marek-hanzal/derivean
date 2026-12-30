#pragma once

#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

// Single-octave SoA 8-corner vector lattice cache ordered [000,010, 100,110, 001,011, 101,111] for zero-copy
// 4-load Highway SIMD trilinear blending (100% bitwise identical to scalar trilinear interpolation).
struct GeologicalDomainWarpOctaveCellCache {
    std::int64_t cellOriginX = 0;
    std::int64_t cellOriginY = 0;
    std::int64_t cellOriginZ = 0;
    std::uint64_t seedState = 0U;
    alignas(32) std::array<double, 8U> cornerX{};
    alignas(32) std::array<double, 8U> cornerY{};
    alignas(32) std::array<double, 8U> cornerZ{};
    bool valid = false;
};

// Single-channel 8-corner scalar lattice cache shared across Passes 3 and 5 (alcove, flute, talus, snow, soil).
struct GeologicalScalarLatticeCellCache {
    std::int64_t cellOriginX = 0;
    std::int64_t cellOriginY = 0;
    std::int64_t cellOriginZ = 0;
    std::uint64_t seedState = 0U;
    alignas(32) std::array<double, 8U> cornerValues{};
    bool valid = false;
};

struct GeologicalDomainWarpLatticeCache {
    std::array<GeologicalDomainWarpOctaveCellCache, 3U> octaves{};
    GeologicalScalarLatticeCellCache alcoveCache{};
    GeologicalScalarLatticeCellCache fluteCache{};
    GeologicalScalarLatticeCellCache talusCache{};
    GeologicalScalarLatticeCellCache snowCrevasseCache{};
    GeologicalScalarLatticeCellCache soilMesoCache{};
    GeologicalScalarLatticeCellCache soilFineCache{};
};

// Zero-copy Highway SIMD trilinear blend over pre-ordered corners [000,010, 100,110, 001,011, 101,111].
[[nodiscard]] inline double blendTrilinearReorderedHighway(const double* corners, double weightX, double weightY,
                                                           double weightZ) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2U> pairTag;
    const auto blendWeightX = highway::Set(pairTag, weightX);
    const auto blendWeightY = highway::Set(pairTag, weightY);

    const auto xZeroLow = highway::Load(pairTag, corners + 0U);
    const auto xOneLow = highway::Load(pairTag, corners + 2U);
    const auto xZeroHigh = highway::Load(pairTag, corners + 4U);
    const auto xOneHigh = highway::Load(pairTag, corners + 6U);
    const auto blendedAlongXLow = highway::MulAdd(blendWeightX, highway::Sub(xOneLow, xZeroLow), xZeroLow);
    const auto blendedAlongXHigh = highway::MulAdd(blendWeightX, highway::Sub(xOneHigh, xZeroHigh), xZeroHigh);

    const auto yZeroPair = highway::InterleaveLower(pairTag, blendedAlongXLow, blendedAlongXHigh);
    const auto yOnePair = highway::InterleaveUpper(pairTag, blendedAlongXLow, blendedAlongXHigh);
    const auto blendedAlongY = highway::MulAdd(blendWeightY, highway::Sub(yOnePair, yZeroPair), yZeroPair);
    return highway::GetLane(blendedAlongY) +
           weightZ * (highway::ExtractLane(blendedAlongY, 1U) - highway::GetLane(blendedAlongY));
}

// Cached C2 quintic scalar 3D lattice noise in [-1, 1], 100% bitwise identical to evaluateSmoothLatticeNoiseSigned.
[[nodiscard]] inline double evaluateSmoothLatticeNoiseSignedCached(
    const core::Vector3Double& positionMeters, double cellScaleMeters, std::uint64_t seedState,
    GeologicalScalarLatticeCellCache* scalarCache = nullptr) noexcept {
    if (!(cellScaleMeters > 1.0e-6) || !core::finitePosition(positionMeters)) {
        return 0.0;
    }
    const double inverseScale = 1.0 / cellScaleMeters;
    const double scaledX = positionMeters.coordinateX * inverseScale;
    const double scaledY = positionMeters.coordinateY * inverseScale;
    const double scaledZ = positionMeters.coordinateZ * inverseScale;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto originX = static_cast<std::int64_t>(floorX);
    const auto originY = static_cast<std::int64_t>(floorY);
    const auto originZ = static_cast<std::int64_t>(floorZ);
    const double fractionX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double fractionY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double fractionZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);
    const double weightX = fractionX * fractionX * fractionX * (fractionX * (fractionX * 6.0 - 15.0) + 10.0);
    const double weightY = fractionY * fractionY * fractionY * (fractionY * (fractionY * 6.0 - 15.0) + 10.0);
    const double weightZ = fractionZ * fractionZ * fractionZ * (fractionZ * (fractionZ * 6.0 - 15.0) + 10.0);

    alignas(32) std::array<double, 8U> localCorners{};
    const double* corners = localCorners.data();
    if (scalarCache != nullptr && scalarCache->valid && scalarCache->seedState == seedState &&
        scalarCache->cellOriginX == originX && scalarCache->cellOriginY == originY &&
        scalarCache->cellOriginZ == originZ) {
        corners = scalarCache->cornerValues.data();
    } else {
        auto& destinationCorners = scalarCache != nullptr ? scalarCache->cornerValues : localCorners;
        const auto cornerValue = [seedState](std::int64_t latticeX, std::int64_t latticeY,
                                             std::int64_t latticeZ) noexcept {
            return 2.0 * convertBitsToUnitDouble(hashLatticeCoordinates(latticeX, latticeY, latticeZ, seedState)) - 1.0;
        };
        // Pre-ordered [000,010, 100,110, 001,011, 101,111] for zero-copy Highway pair loads.
        destinationCorners[0U] = cornerValue(originX, originY, originZ);
        destinationCorners[1U] = cornerValue(originX, originY + 1, originZ);
        destinationCorners[2U] = cornerValue(originX + 1, originY, originZ);
        destinationCorners[3U] = cornerValue(originX + 1, originY + 1, originZ);
        destinationCorners[4U] = cornerValue(originX, originY, originZ + 1);
        destinationCorners[5U] = cornerValue(originX, originY + 1, originZ + 1);
        destinationCorners[6U] = cornerValue(originX + 1, originY, originZ + 1);
        destinationCorners[7U] = cornerValue(originX + 1, originY + 1, originZ + 1);
        if (scalarCache != nullptr) {
            scalarCache->cellOriginX = originX;
            scalarCache->cellOriginY = originY;
            scalarCache->cellOriginZ = originZ;
            scalarCache->seedState = seedState;
            scalarCache->valid = true;
            corners = scalarCache->cornerValues.data();
        }
    }
    return blendTrilinearReorderedHighway(corners, weightX, weightY, weightZ);
}

// Single-pass 3-channel C2 quintic trilinear lattice noise returning three decorrelated signed [-1, 1] offsets.
[[nodiscard]] inline core::Vector3Double evaluateSmoothLatticeVectorNoise3D(
    const core::Vector3Double& positionMeters, double cellScaleMeters, std::uint64_t seedState,
    GeologicalDomainWarpOctaveCellCache* octaveCache = nullptr) noexcept {
    if (!(cellScaleMeters > 1.0e-6) || !core::finitePosition(positionMeters)) {
        return core::Vector3Double{0.0, 0.0, 0.0};
    }

    const double inverseScale = 1.0 / cellScaleMeters;
    const double scaledX = positionMeters.coordinateX * inverseScale;
    const double scaledY = positionMeters.coordinateY * inverseScale;
    const double scaledZ = positionMeters.coordinateZ * inverseScale;
    const double floorX = std::floor(scaledX);
    const double floorY = std::floor(scaledY);
    const double floorZ = std::floor(scaledZ);
    const auto originX = static_cast<std::int64_t>(floorX);
    const auto originY = static_cast<std::int64_t>(floorY);
    const auto originZ = static_cast<std::int64_t>(floorZ);
    const double fractionX = std::clamp(scaledX - floorX, 0.0, 1.0);
    const double fractionY = std::clamp(scaledY - floorY, 0.0, 1.0);
    const double fractionZ = std::clamp(scaledZ - floorZ, 0.0, 1.0);
    const double weightX = fractionX * fractionX * fractionX * (fractionX * (fractionX * 6.0 - 15.0) + 10.0);
    const double weightY = fractionY * fractionY * fractionY * (fractionY * (fractionY * 6.0 - 15.0) + 10.0);
    const double weightZ = fractionZ * fractionZ * fractionZ * (fractionZ * (fractionZ * 6.0 - 15.0) + 10.0);

    alignas(32) std::array<double, 8U> localX{};
    alignas(32) std::array<double, 8U> localY{};
    alignas(32) std::array<double, 8U> localZ{};
    const double* cornerValuesX = localX.data();
    const double* cornerValuesY = localY.data();
    const double* cornerValuesZ = localZ.data();
    if (octaveCache != nullptr && octaveCache->valid && octaveCache->seedState == seedState &&
        octaveCache->cellOriginX == originX && octaveCache->cellOriginY == originY &&
        octaveCache->cellOriginZ == originZ) {
        cornerValuesX = octaveCache->cornerX.data();
        cornerValuesY = octaveCache->cornerY.data();
        cornerValuesZ = octaveCache->cornerZ.data();
    } else {
        const std::uint64_t mixedXZero = static_cast<std::uint64_t>(originX) * 0x9E3779B97F4A7C15ULL;
        const std::uint64_t mixedXOne = static_cast<std::uint64_t>(originX + 1) * 0x9E3779B97F4A7C15ULL;
        const std::uint64_t mixedYZero = (static_cast<std::uint64_t>(originY) * 0xBF58476D1CE4E5B9ULL) << 1U;
        const std::uint64_t mixedYOne = (static_cast<std::uint64_t>(originY + 1) * 0xBF58476D1CE4E5B9ULL) << 1U;
        const std::uint64_t mixedZZero = (static_cast<std::uint64_t>(originZ) * 0x94D049BB133111EBULL) << 2U;
        const std::uint64_t mixedZOne = (static_cast<std::uint64_t>(originZ + 1) * 0x94D049BB133111EBULL) << 2U;

        auto& destinationX = octaveCache != nullptr ? octaveCache->cornerX : localX;
        auto& destinationY = octaveCache != nullptr ? octaveCache->cornerY : localY;
        auto& destinationZ = octaveCache != nullptr ? octaveCache->cornerZ : localZ;
        const auto writeCorner = [&](std::size_t slot, std::uint64_t keyX, std::uint64_t keyY,
                                     std::uint64_t keyZ) noexcept {
            constexpr double inverseTwentyOneBitSignedScale = 2.0 / 2'097'151.0;
            const std::uint64_t cornerHash = mixSplitMix64Bits(seedState ^ keyX ^ keyY ^ keyZ);
            destinationX[slot] = static_cast<double>(cornerHash & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0;
            destinationY[slot] =
                static_cast<double>((cornerHash >> 21U) & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0;
            destinationZ[slot] =
                static_cast<double>((cornerHash >> 42U) & 0x1FFFFFULL) * inverseTwentyOneBitSignedScale - 1.0;
        };
        // Pre-ordered [000,010, 100,110, 001,011, 101,111] for zero-copy Highway pair loads.
        writeCorner(0U, mixedXZero, mixedYZero, mixedZZero);
        writeCorner(1U, mixedXZero, mixedYOne, mixedZZero);
        writeCorner(2U, mixedXOne, mixedYZero, mixedZZero);
        writeCorner(3U, mixedXOne, mixedYOne, mixedZZero);
        writeCorner(4U, mixedXZero, mixedYZero, mixedZOne);
        writeCorner(5U, mixedXZero, mixedYOne, mixedZOne);
        writeCorner(6U, mixedXOne, mixedYZero, mixedZOne);
        writeCorner(7U, mixedXOne, mixedYOne, mixedZOne);
        if (octaveCache != nullptr) {
            octaveCache->cellOriginX = originX;
            octaveCache->cellOriginY = originY;
            octaveCache->cellOriginZ = originZ;
            octaveCache->seedState = seedState;
            octaveCache->valid = true;
            cornerValuesX = octaveCache->cornerX.data();
            cornerValuesY = octaveCache->cornerY.data();
            cornerValuesZ = octaveCache->cornerZ.data();
        }
    }

    return core::Vector3Double{
        blendTrilinearReorderedHighway(cornerValuesX, weightX, weightY, weightZ),
        blendTrilinearReorderedHighway(cornerValuesY, weightX, weightY, weightZ),
        blendTrilinearReorderedHighway(cornerValuesZ, weightX, weightY, weightZ),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
