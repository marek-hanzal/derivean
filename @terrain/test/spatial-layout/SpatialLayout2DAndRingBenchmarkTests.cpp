#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"
#include "spatial-layout/SpatialLayoutTests.hpp"

#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool benchmark2DCrossAxisGradientStencil() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t side2D = 2048U;
    constexpr std::uint32_t cellCount2D = side2D * side2D;
    constexpr std::uint32_t tilesPerSide2D = side2D >> tiledGrid2DTileDimensionShift;
    std::vector<float> heightRowMajor(cellCount2D);
    std::vector<float> heightMortonTiled(cellCount2D);
    for (std::uint32_t coordinateY = 0U; coordinateY < side2D; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < side2D; ++coordinateX) {
            const float elevation = static_cast<float>(((coordinateX * 131U) ^ (coordinateY * 977U)) & 1023U) * 0.0625f;
            heightRowMajor[coordinateY * side2D + coordinateX] = elevation;
            heightMortonTiled[encodeMortonTiledIndex2D(coordinateX, coordinateY)] = elevation;
        }
    }

    double rowMajorGradientSum = 0.0;
    const double rowMajorGradientMilliseconds = measureMedianMilliseconds([&]() {
        double sum = 0.0;
        for (std::uint32_t coordinateX = 1U; coordinateX < side2D - 1U; ++coordinateX) {
            for (std::uint32_t coordinateY = 1U; coordinateY < side2D - 1U; ++coordinateY) {
                const std::uint32_t centerIndex = coordinateY * side2D + coordinateX;
                const float gradientX = heightRowMajor[centerIndex + 1U] - heightRowMajor[centerIndex - 1U];
                const float gradientY = heightRowMajor[centerIndex + side2D] - heightRowMajor[centerIndex - side2D];
                sum += static_cast<double>(gradientX * gradientX + gradientY * gradientY);
            }
        }
        rowMajorGradientSum = sum;
        return sum;
    });

    double mortonTiledGradientSum = 0.0;
    const double mortonTiledGradientMilliseconds = measureMedianMilliseconds([&]() {
        double sum = 0.0;
        for (std::uint32_t tileCoordinateX = 0U; tileCoordinateX < tilesPerSide2D; ++tileCoordinateX) {
            const std::uint32_t mortonTileX = dilateBits2D(tileCoordinateX);
            const std::uint32_t localStartX = (tileCoordinateX == 0U) ? 1U : 0U;
            const std::uint32_t localEndX = (tileCoordinateX + 1U == tilesPerSide2D) ? 6U : 7U;
            for (std::uint32_t tileCoordinateY = 0U; tileCoordinateY < tilesPerSide2D; ++tileCoordinateY) {
                const std::uint32_t mortonTileY = encodeMorton2DShiftedY(tileCoordinateY);
                const float* const centerTile = &heightMortonTiled[(mortonTileY | mortonTileX) << 6U];
                const float* const westTile =
                    (tileCoordinateX > 0U)
                        ? &heightMortonTiled[(mortonTileY | dilateBits2D(tileCoordinateX - 1U)) << 6U]
                        : centerTile;
                const float* const eastTile =
                    (tileCoordinateX + 1U < tilesPerSide2D)
                        ? &heightMortonTiled[(mortonTileY | dilateBits2D(tileCoordinateX + 1U)) << 6U]
                        : centerTile;
                const float* const northTile =
                    (tileCoordinateY > 0U)
                        ? &heightMortonTiled[(encodeMorton2DShiftedY(tileCoordinateY - 1U) | mortonTileX) << 6U]
                        : centerTile;
                const float* const southTile =
                    (tileCoordinateY + 1U < tilesPerSide2D)
                        ? &heightMortonTiled[(encodeMorton2DShiftedY(tileCoordinateY + 1U) | mortonTileX) << 6U]
                        : centerTile;
                const std::uint32_t localStartY = (tileCoordinateY == 0U) ? 1U : 0U;
                const std::uint32_t localEndY = (tileCoordinateY + 1U == tilesPerSide2D) ? 6U : 7U;
                for (std::uint32_t localX = localStartX; localX <= localEndX; ++localX) {
                    for (std::uint32_t localY = localStartY; localY <= localEndY; ++localY) {
                        const std::uint32_t cellOffset = (localY << 3U) | localX;
                        const float westValue =
                            (localX > 0U) ? centerTile[cellOffset - 1U] : westTile[(localY << 3U) | 7U];
                        const float eastValue = (localX < 7U) ? centerTile[cellOffset + 1U] : eastTile[localY << 3U];
                        const float northValue =
                            (localY > 0U) ? centerTile[cellOffset - 8U] : northTile[(7U << 3U) | localX];
                        const float southValue = (localY < 7U) ? centerTile[cellOffset + 8U] : southTile[localX];
                        const float gradientX = eastValue - westValue;
                        const float gradientY = southValue - northValue;
                        sum += static_cast<double>(gradientX * gradientX + gradientY * gradientY);
                    }
                }
            }
        }
        mortonTiledGradientSum = sum;
        return sum;
    });

    std::printf("  [Bench 4] 2D Cross-Axis 4-Neighbor Stencil (2048x2048): row-major=%.3f ms | "
                "morton-tiled-8x8=%.3f ms | speedup=%.2fx\n",
                rowMajorGradientMilliseconds, mortonTiledGradientMilliseconds,
                rowMajorGradientMilliseconds / std::max(mortonTiledGradientMilliseconds, 1.0e-6));
    return std::abs(rowMajorGradientSum - mortonTiledGradientSum) == 0.0;
}

[[nodiscard]] bool benchmark3DRingColumnSweep() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t dimensionX = 64U;
    constexpr std::uint32_t dimensionY = 32U;
    constexpr std::uint32_t dimensionZ = 64U;
    constexpr std::uint32_t totalCells3D = dimensionX * dimensionY * dimensionZ;
    std::vector<glm::ivec3> rowMajorCoordinates(totalCells3D);
    std::vector<std::uint32_t> rowMajorSlots(totalCells3D);
    std::vector<glm::ivec3> mortonTiledCoordinates(totalCells3D);
    std::vector<std::uint32_t> mortonTiledSlots(totalCells3D);
    const CompactMorton3DLayoutDescriptor microBrickLayout =
        makeCompactMorton3DLayoutDescriptor(dimensionX >> 2U, dimensionY >> 2U, dimensionZ >> 2U);
    for (std::uint32_t coordinateZ = 0U; coordinateZ < dimensionZ; ++coordinateZ) {
        for (std::uint32_t coordinateY = 0U; coordinateY < dimensionY; ++coordinateY) {
            for (std::uint32_t coordinateX = 0U; coordinateX < dimensionX; ++coordinateX) {
                const std::uint32_t rowIndex = (coordinateZ * dimensionY + coordinateY) * dimensionX + coordinateX;
                const std::uint32_t mortonTiledIndex =
                    encodeMortonTiled4x4x4VerticalFirst3D(microBrickLayout, coordinateX, coordinateY, coordinateZ);
                const glm::ivec3 brickCoordinate{static_cast<std::int32_t>(coordinateX),
                                                 static_cast<std::int32_t>(coordinateY),
                                                 static_cast<std::int32_t>(coordinateZ)};
                const std::uint32_t slotValue = (coordinateZ << 12U) | (coordinateY << 6U) | coordinateX;
                rowMajorCoordinates[rowIndex] = brickCoordinate;
                rowMajorSlots[rowIndex] = slotValue;
                mortonTiledCoordinates[mortonTiledIndex] = brickCoordinate;
                mortonTiledSlots[mortonTiledIndex] = slotValue;
            }
        }
    }

    constexpr std::uint32_t sweepRepeats = 40U;
    std::uint64_t rowMajor3DChecksum = 0U;
    const double rowMajor3DMilliseconds = measureMedianMilliseconds([&]() {
        std::uint64_t accumulator = 0U;
        for (std::uint32_t repeatIndex = 0U; repeatIndex < sweepRepeats; ++repeatIndex) {
            for (std::uint32_t coordinateZ = 0U; coordinateZ < dimensionZ; ++coordinateZ) {
                for (std::uint32_t coordinateX = 0U; coordinateX < dimensionX; ++coordinateX) {
                    for (std::uint32_t coordinateY = 0U; coordinateY < dimensionY; ++coordinateY) {
                        const std::uint32_t flatIndex =
                            (coordinateZ * dimensionY + coordinateY) * dimensionX + coordinateX;
                        const glm::ivec3 coordinate = rowMajorCoordinates[flatIndex];
                        accumulator += static_cast<std::uint64_t>(rowMajorSlots[flatIndex]) +
                                       static_cast<std::uint64_t>(coordinate.x + coordinate.y + coordinate.z);
                    }
                }
            }
        }
        rowMajor3DChecksum = accumulator;
        return accumulator;
    });

    std::uint64_t mortonTiled3DChecksum = 0U;
    const double mortonTiled3DMilliseconds = measureMedianMilliseconds([&]() {
        std::uint64_t accumulator = 0U;
        for (std::uint32_t repeatIndex = 0U; repeatIndex < sweepRepeats; ++repeatIndex) {
            for (std::uint32_t coordinateZ = 0U; coordinateZ < dimensionZ; ++coordinateZ) {
                const std::uint32_t microBrickZ = coordinateZ >> 2U;
                const std::uint32_t intraBrickZ = (coordinateZ & 3U) << 4U;
                for (std::uint32_t coordinateX = 0U; coordinateX < dimensionX; ++coordinateX) {
                    const std::uint32_t columnBase =
                        encodeCompactMorton3D(microBrickLayout, coordinateX >> 2U, 0U, microBrickZ);
                    const std::uint32_t intraHorizontal = intraBrickZ | ((coordinateX & 3U) << 2U);
                    for (std::uint32_t microBrickY = 0U; microBrickY < (dimensionY >> 2U); ++microBrickY) {
                        const std::uint32_t brickBase =
                            ((columnBase | morton3DShiftedSmallYTable[microBrickY]) << 6U) | intraHorizontal;
                        for (std::uint32_t localY = 0U; localY < 4U; ++localY) {
                            const std::uint32_t flatIndex = brickBase | localY;
                            const glm::ivec3 coordinate = mortonTiledCoordinates[flatIndex];
                            accumulator += static_cast<std::uint64_t>(mortonTiledSlots[flatIndex]) +
                                           static_cast<std::uint64_t>(coordinate.x + coordinate.y + coordinate.z);
                        }
                    }
                }
            }
        }
        mortonTiled3DChecksum = accumulator;
        return accumulator;
    });

    std::printf("  [Bench 5] 3D Brick Pool Ring 3 Column Sweep (64x32x64 x %u): row-major=%.3f ms | "
                "morton3D-4x4x4=%.3f ms | speedup=%.2fx\n",
                sweepRepeats, rowMajor3DMilliseconds, mortonTiled3DMilliseconds,
                rowMajor3DMilliseconds / std::max(mortonTiled3DMilliseconds, 1.0e-6));
    return rowMajor3DChecksum == mortonTiled3DChecksum;
}

} // namespace

bool runSpatialLayout2DAndRingBenchmarks() {
    return benchmark2DCrossAxisGradientStencil() && benchmark3DRingColumnSweep();
}

} // namespace derivean::terrain::test
