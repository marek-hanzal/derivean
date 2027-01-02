#include "spatial-layout/SpatialLayoutTests.hpp"

#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode3D.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"

#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool verifyMorton3DBijectionAndNeighbors() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t side = 32U;
    constexpr std::uint32_t totalCells = side * side * side;
    constexpr std::uint32_t cubeMask = totalCells - 1U;
    std::vector<std::uint8_t> visited(totalCells, 0U);

    for (std::uint32_t coordinateZ = 0U; coordinateZ < side; ++coordinateZ) {
        for (std::uint32_t coordinateY = 0U; coordinateY < side; ++coordinateY) {
            for (std::uint32_t coordinateX = 0U; coordinateX < side; ++coordinateX) {
                const std::uint32_t code = encodeMorton3D(coordinateX, coordinateY, coordinateZ);
                if (code >= totalCells || visited[code] != 0U) {
                    std::fprintf(stderr, "Morton3D collision at (%u, %u, %u)\n", coordinateX, coordinateY, coordinateZ);
                    return false;
                }
                visited[code] = 1U;
                if (decodeMorton3D(code) != SpatialCoordinates3D{coordinateX, coordinateY, coordinateZ}) {
                    return false;
                }
                if (incrementMorton3DXWrapped(code, cubeMask) !=
                        encodeMorton3D((coordinateX + 1U) & (side - 1U), coordinateY, coordinateZ) ||
                    decrementMorton3DXWrapped(code, cubeMask) !=
                        encodeMorton3D((coordinateX - 1U) & (side - 1U), coordinateY, coordinateZ) ||
                    incrementMorton3DYWrapped(code, cubeMask) !=
                        encodeMorton3D(coordinateX, (coordinateY + 1U) & (side - 1U), coordinateZ) ||
                    decrementMorton3DYWrapped(code, cubeMask) !=
                        encodeMorton3D(coordinateX, (coordinateY - 1U) & (side - 1U), coordinateZ) ||
                    incrementMorton3DZWrapped(code, cubeMask) !=
                        encodeMorton3D(coordinateX, coordinateY, (coordinateZ + 1U) & (side - 1U)) ||
                    decrementMorton3DZWrapped(code, cubeMask) !=
                        encodeMorton3D(coordinateX, coordinateY, (coordinateZ - 1U) & (side - 1U))) {
                    std::fprintf(stderr, "Morton3D wrapped neighbor mismatch at (%u, %u, %u)\n", coordinateX,
                                 coordinateY, coordinateZ);
                    return false;
                }
            }
        }
    }

    constexpr std::array<std::uint32_t, 4U> boundaryValues{0U, 1U, 512U, morton3DMaximumCoordinate};
    for (const std::uint32_t coordinateZ : boundaryValues) {
        for (const std::uint32_t coordinateY : boundaryValues) {
            for (const std::uint32_t coordinateX : boundaryValues) {
                const std::uint32_t code = encodeMorton3D(coordinateX, coordinateY, coordinateZ);
                if (decodeMorton3D(code) != SpatialCoordinates3D{coordinateX, coordinateY, coordinateZ} ||
                    decodeMorton3D(incrementMorton3DX(code)) !=
                        SpatialCoordinates3D{(coordinateX + 1U) & morton3DMaximumCoordinate, coordinateY,
                                             coordinateZ} ||
                    decodeMorton3D(decrementMorton3DX(code)) !=
                        SpatialCoordinates3D{(coordinateX - 1U) & morton3DMaximumCoordinate, coordinateY,
                                             coordinateZ} ||
                    decodeMorton3D(incrementMorton3DY(code)) !=
                        SpatialCoordinates3D{coordinateX, (coordinateY + 1U) & morton3DMaximumCoordinate,
                                             coordinateZ} ||
                    decodeMorton3D(decrementMorton3DY(code)) !=
                        SpatialCoordinates3D{coordinateX, (coordinateY - 1U) & morton3DMaximumCoordinate,
                                             coordinateZ} ||
                    decodeMorton3D(incrementMorton3DZ(code)) !=
                        SpatialCoordinates3D{coordinateX, coordinateY,
                                             (coordinateZ + 1U) & morton3DMaximumCoordinate} ||
                    decodeMorton3D(decrementMorton3DZ(code)) !=
                        SpatialCoordinates3D{coordinateX, coordinateY,
                                             (coordinateZ - 1U) & morton3DMaximumCoordinate}) {
                    std::fprintf(stderr, "Morton3D 10-bit boundary step mismatch\n");
                    return false;
                }
            }
        }
    }
    return true;
}

[[nodiscard]] bool verifyCompactAndHybridTiledMorton3DShapes() {
    using namespace derivean::terrain::spatialLayout;
    for (std::uint32_t coordinateY = 0U; coordinateY < 8U; ++coordinateY) {
        if (morton3DShiftedSmallYTable[coordinateY] != (dilateBits3D(coordinateY) << 1U)) {
            return false;
        }
    }

    constexpr std::array<std::array<std::uint32_t, 3U>, 7U> shapes{{
        {32U, 32U, 32U},
        {64U, 32U, 64U},
        {16U, 64U, 16U},
        {64U, 16U, 32U},
        {16U, 32U, 64U},
        {32U, 64U, 16U},
        {32U, 1U, 16U},
    }};
    for (const auto& shape : shapes) {
        const CompactMorton3DLayoutDescriptor descriptor =
            makeCompactMorton3DLayoutDescriptor(shape[0U], shape[1U], shape[2U]);
        if (!descriptor.valid || descriptor.totalCellCount != shape[0U] * shape[1U] * shape[2U]) {
            std::fprintf(stderr, "CompactMorton3D descriptor invalid for %ux%ux%u\n", shape[0U], shape[1U], shape[2U]);
            return false;
        }
        std::vector<std::uint8_t> visited(descriptor.totalCellCount, 0U);
        for (std::uint32_t coordinateZ = 0U; coordinateZ < shape[2U]; ++coordinateZ) {
            for (std::uint32_t coordinateY = 0U; coordinateY < shape[1U]; ++coordinateY) {
                for (std::uint32_t coordinateX = 0U; coordinateX < shape[0U]; ++coordinateX) {
                    const std::uint32_t index =
                        encodeCompactMorton3D(descriptor, coordinateX, coordinateY, coordinateZ);
                    if (index >= descriptor.totalCellCount || visited[index] != 0U ||
                        decodeCompactMorton3D(descriptor, index) !=
                            SpatialCoordinates3D{coordinateX, coordinateY, coordinateZ}) {
                        std::fprintf(stderr, "CompactMorton3D bijection mismatch for %ux%ux%u\n", shape[0U], shape[1U],
                                     shape[2U]);
                        return false;
                    }
                    visited[index] = 1U;
                }
            }
        }
    }
    if (makeCompactMorton3DLayoutDescriptor(48U, 32U, 32U).valid) {
        return false;
    }

    constexpr std::array<std::array<std::uint32_t, 3U>, 2U> tiledShapes{{{32U, 32U, 32U}, {64U, 32U, 64U}}};
    for (const auto& shape : tiledShapes) {
        const CompactMorton3DLayoutDescriptor microBrickLayout =
            makeCompactMorton3DLayoutDescriptor(shape[0U] >> 2U, shape[1U] >> 2U, shape[2U] >> 2U);
        const std::uint32_t totalCells = shape[0U] * shape[1U] * shape[2U];
        std::vector<std::uint8_t> visited(totalCells, 0U);
        for (std::uint32_t coordinateZ = 0U; coordinateZ < shape[2U]; ++coordinateZ) {
            for (std::uint32_t coordinateY = 0U; coordinateY < shape[1U]; ++coordinateY) {
                for (std::uint32_t coordinateX = 0U; coordinateX < shape[0U]; ++coordinateX) {
                    const std::uint32_t tiledIndex =
                        encodeMortonTiled4x4x4VerticalFirst3D(microBrickLayout, coordinateX, coordinateY, coordinateZ);
                    if (tiledIndex >= totalCells || visited[tiledIndex] != 0U ||
                        decodeMortonTiled4x4x4VerticalFirst3D(microBrickLayout, tiledIndex) !=
                            SpatialCoordinates3D{coordinateX, coordinateY, coordinateZ}) {
                        std::fprintf(stderr, "MortonTiled4x4x4 3D bijection mismatch for %ux%ux%u\n", shape[0U],
                                     shape[1U], shape[2U]);
                        return false;
                    }
                    visited[tiledIndex] = 1U;
                }
            }
        }
    }

    MortonGrid3D<std::uint32_t> mortonGrid3D{};
    initializeMortonGrid3D(mortonGrid3D, 16U, 8U, 16U, 0U);
    for (std::uint32_t coordinateZ = 0U; coordinateZ < 16U; ++coordinateZ) {
        for (std::uint32_t coordinateY = 0U; coordinateY < 8U; ++coordinateY) {
            for (std::uint32_t coordinateX = 0U; coordinateX < 16U; ++coordinateX) {
                const std::uint32_t value = (coordinateZ << 16U) | (coordinateY << 8U) | coordinateX;
                writeMortonGrid3D(mortonGrid3D, coordinateX, coordinateY, coordinateZ, value);
                if (readMortonGrid3D(mortonGrid3D, coordinateX, coordinateY, coordinateZ) != value) {
                    return false;
                }
            }
        }
    }
    return true;
}

} // namespace

bool checkSpatialLayout3DBijection() {
    return verifyMorton3DBijectionAndNeighbors() && verifyCompactAndHybridTiledMorton3DShapes();
}

} // namespace derivean::terrain::test
