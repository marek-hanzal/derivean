#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"
#include "spatial-layout/SpatialLayoutTests.hpp"

#include "spatial-layout/fn/MortonCode3D.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {

bool runSpatialLayout3DLaplacianBenchmark() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t side3D = 256U;
    constexpr std::uint32_t cellCount3D = side3D * side3D * side3D;
    constexpr std::uint32_t bricksPerSide = side3D >> mortonBrick8DimensionShift;
    constexpr std::uint32_t brickMask = bricksPerSide * bricksPerSide * bricksPerSide - 1U;
    std::vector<float> volumeRowMajor(cellCount3D);
    std::vector<float> volumeMortonBricks(cellCount3D);
    for (std::uint32_t coordinateZ = 0U; coordinateZ < side3D; ++coordinateZ) {
        const std::uint32_t brickZ = dilateBits3D(coordinateZ >> 3U) << 2U;
        const std::uint32_t localZ = (coordinateZ & 7U) << 6U;
        for (std::uint32_t coordinateY = 0U; coordinateY < side3D; ++coordinateY) {
            const std::uint32_t brickYZ = brickZ | (dilateBits3D(coordinateY >> 3U) << 1U);
            const std::uint32_t localYZ = localZ | ((coordinateY & 7U) << 3U);
            const std::uint32_t rowBase = (coordinateZ * side3D + coordinateY) * side3D;
            for (std::uint32_t coordinateX = 0U; coordinateX < side3D; ++coordinateX) {
                const float value =
                    static_cast<float>(((coordinateX * 37U) ^ (coordinateY * 91U) ^ (coordinateZ * 151U)) & 1023U) *
                    0.0625f;
                volumeRowMajor[rowBase + coordinateX] = value;
                volumeMortonBricks[((brickYZ | dilateBits3D(coordinateX >> 3U)) << 9U) | localYZ | (coordinateX & 7U)] =
                    value;
            }
        }
    }
    std::vector<float> outputRowMajor(cellCount3D, 0.0f);
    std::vector<float> outputMortonBricks(cellCount3D, 0.0f);

    double volumeRowSum = 0.0;
    const double volumeRowMilliseconds = measureMedianMilliseconds(
        [&]() {
            double sum = 0.0;
            for (std::uint32_t coordinateZ = 1U; coordinateZ < side3D - 1U; ++coordinateZ) {
                for (std::uint32_t coordinateX = 1U; coordinateX < side3D - 1U; ++coordinateX) {
                    for (std::uint32_t coordinateY = 1U; coordinateY < side3D - 1U; ++coordinateY) {
                        const std::uint32_t centerIndex = (coordinateZ * side3D + coordinateY) * side3D + coordinateX;
                        const float laplacian =
                            volumeRowMajor[centerIndex - 1U] + volumeRowMajor[centerIndex + 1U] +
                            volumeRowMajor[centerIndex - side3D] + volumeRowMajor[centerIndex + side3D] +
                            volumeRowMajor[centerIndex - side3D * side3D] +
                            volumeRowMajor[centerIndex + side3D * side3D] - 6.0f * volumeRowMajor[centerIndex];
                        outputRowMajor[centerIndex] = laplacian;
                        sum += static_cast<double>(laplacian);
                    }
                }
            }
            volumeRowSum = sum;
            return sum;
        },
        3U);

    double volumeBrickSum = 0.0;
    const double volumeBrickMilliseconds = measureMedianMilliseconds(
        [&]() {
            double sum = 0.0;
            for (std::uint32_t brickCode = 0U; brickCode <= brickMask; ++brickCode) {
                const SpatialCoordinates3D brickCoordinates = decodeMorton3D(brickCode);
                const float* const centerBrick = &volumeMortonBricks[brickCode << 9U];
                float* const destinationBrick = &outputMortonBricks[brickCode << 9U];
                const float* const westBrick =
                    &volumeMortonBricks[decrementMorton3DXWrapped(brickCode, brickMask) << 9U];
                const float* const eastBrick =
                    &volumeMortonBricks[incrementMorton3DXWrapped(brickCode, brickMask) << 9U];
                const float* const downBrick =
                    &volumeMortonBricks[decrementMorton3DYWrapped(brickCode, brickMask) << 9U];
                const float* const upBrick = &volumeMortonBricks[incrementMorton3DYWrapped(brickCode, brickMask) << 9U];
                const float* const backBrick =
                    &volumeMortonBricks[decrementMorton3DZWrapped(brickCode, brickMask) << 9U];
                const float* const frontBrick =
                    &volumeMortonBricks[incrementMorton3DZWrapped(brickCode, brickMask) << 9U];
                const std::uint32_t startZ = (brickCoordinates.coordinateZ == 0U) ? 1U : 0U;
                const std::uint32_t endZ = (brickCoordinates.coordinateZ + 1U == bricksPerSide) ? 7U : 8U;
                const std::uint32_t startY = (brickCoordinates.coordinateY == 0U) ? 1U : 0U;
                const std::uint32_t endY = (brickCoordinates.coordinateY + 1U == bricksPerSide) ? 7U : 8U;
                const std::uint32_t startX = (brickCoordinates.coordinateX == 0U) ? 1U : 0U;
                const std::uint32_t endX = (brickCoordinates.coordinateX + 1U == bricksPerSide) ? 7U : 8U;
                for (std::uint32_t localZ = startZ; localZ < endZ; ++localZ) {
                    const float* const minusZSource =
                        (localZ > 0U) ? (centerBrick + ((localZ - 1U) << 6U)) : (backBrick + (7U << 6U));
                    const float* const plusZSource = (localZ < 7U) ? (centerBrick + ((localZ + 1U) << 6U)) : frontBrick;
                    for (std::uint32_t localY = startY; localY < endY; ++localY) {
                        const std::uint32_t rowOffset = (localZ << 6U) | (localY << 3U);
                        const float* const rowCenter = centerBrick + rowOffset;
                        const float* const rowMinusY =
                            (localY > 0U) ? (rowCenter - 8U) : (downBrick + ((localZ << 6U) | (7U << 3U)));
                        const float* const rowPlusY = (localY < 7U) ? (rowCenter + 8U) : (upBrick + (localZ << 6U));
                        const float* const rowMinusZ = minusZSource + (localY << 3U);
                        const float* const rowPlusZ = plusZSource + (localY << 3U);
                        float* const rowDestination = destinationBrick + rowOffset;
                        if (startX == 0U) {
                            const float laplacian = westBrick[rowOffset | 7U] + rowCenter[1U] + rowMinusY[0U] +
                                                    rowPlusY[0U] + rowMinusZ[0U] + rowPlusZ[0U] - 6.0f * rowCenter[0U];
                            rowDestination[0U] = laplacian;
                            sum += static_cast<double>(laplacian);
                        }
                        for (std::uint32_t localX = 1U; localX < 7U; ++localX) {
                            const float laplacian = rowCenter[localX - 1U] + rowCenter[localX + 1U] +
                                                    rowMinusY[localX] + rowPlusY[localX] + rowMinusZ[localX] +
                                                    rowPlusZ[localX] - 6.0f * rowCenter[localX];
                            rowDestination[localX] = laplacian;
                            sum += static_cast<double>(laplacian);
                        }
                        if (endX == 8U) {
                            const float laplacian = rowCenter[6U] + eastBrick[rowOffset] + rowMinusY[7U] +
                                                    rowPlusY[7U] + rowMinusZ[7U] + rowPlusZ[7U] - 6.0f * rowCenter[7U];
                            rowDestination[7U] = laplacian;
                            sum += static_cast<double>(laplacian);
                        }
                    }
                }
            }
            volumeBrickSum = sum;
            return sum;
        },
        3U);

    std::printf("  [Bench 6] 3D 6-Neighbor SDF Laplacian (256^3, 64 MiB): row-major=%.3f ms | "
                "morton-brick-8x8x8=%.3f ms | speedup=%.2fx\n",
                volumeRowMilliseconds, volumeBrickMilliseconds,
                volumeRowMilliseconds / std::max(volumeBrickMilliseconds, 1.0e-6));
    return std::abs(volumeRowSum - volumeBrickSum) == 0.0;
}

} // namespace derivean::terrain::test
