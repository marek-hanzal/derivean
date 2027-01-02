#include "spatial-layout/SpatialLayoutTests.hpp"

#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool verifyMorton2DBijectionAndNeighbors() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t side = 256U;
    constexpr std::uint32_t totalCells = side * side;
    constexpr std::uint32_t squareMask = totalCells - 1U;
    std::vector<std::uint8_t> visited(totalCells, 0U);

    for (std::uint32_t coordinateY = 0U; coordinateY < side; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < side; ++coordinateX) {
            const std::uint32_t mortonCode = encodeMorton2D(coordinateX, coordinateY);
            if (mortonCode >= totalCells || visited[mortonCode] != 0U) {
                std::fprintf(stderr, "Morton2D collision or range failure at (%u, %u) -> %u\n", coordinateX,
                             coordinateY, mortonCode);
                return false;
            }
            visited[mortonCode] = 1U;
            const SpatialCoordinates2D decoded = decodeMorton2D(mortonCode);
            if (decoded.coordinateX != coordinateX || decoded.coordinateY != coordinateY) {
                std::fprintf(stderr, "Morton2D decode mismatch at (%u, %u)\n", coordinateX, coordinateY);
                return false;
            }
            const std::uint32_t expectedEast = encodeMorton2D((coordinateX + 1U) & (side - 1U), coordinateY);
            const std::uint32_t expectedWest = encodeMorton2D((coordinateX - 1U) & (side - 1U), coordinateY);
            const std::uint32_t expectedSouth = encodeMorton2D(coordinateX, (coordinateY + 1U) & (side - 1U));
            const std::uint32_t expectedNorth = encodeMorton2D(coordinateX, (coordinateY - 1U) & (side - 1U));
            if (incrementMorton2DXWrapped(mortonCode, squareMask) != expectedEast ||
                decrementMorton2DXWrapped(mortonCode, squareMask) != expectedWest ||
                incrementMorton2DYWrapped(mortonCode, squareMask) != expectedSouth ||
                decrementMorton2DYWrapped(mortonCode, squareMask) != expectedNorth) {
                std::fprintf(stderr, "Morton2D wrapped neighbor mismatch at (%u, %u)\n", coordinateX, coordinateY);
                return false;
            }
            const std::uint32_t addedX = addMorton2DX(mortonCode, dilateBits2D(13U));
            const std::uint32_t addedY = addMorton2DY(mortonCode, encodeMorton2DShiftedY(19U));
            if (decodeMorton2D(addedX) !=
                    SpatialCoordinates2D{(coordinateX + 13U) & morton2DMaximumCoordinate, coordinateY} ||
                decodeMorton2D(addedY) !=
                    SpatialCoordinates2D{coordinateX, (coordinateY + 19U) & morton2DMaximumCoordinate}) {
                std::fprintf(stderr, "Morton2D dilated addition mismatch at (%u, %u)\n", coordinateX, coordinateY);
                return false;
            }
        }
    }

    constexpr std::array<std::uint32_t, 5U> boundaryValues{0U, 1U, 255U, 32768U, morton2DMaximumCoordinate};
    for (const std::uint32_t coordinateY : boundaryValues) {
        for (const std::uint32_t coordinateX : boundaryValues) {
            const std::uint32_t code = encodeMorton2D(coordinateX, coordinateY);
            if (decodeMorton2D(code) != SpatialCoordinates2D{coordinateX, coordinateY}) {
                return false;
            }
            if (decodeMorton2D(incrementMorton2DX(code)) !=
                    SpatialCoordinates2D{(coordinateX + 1U) & morton2DMaximumCoordinate, coordinateY} ||
                decodeMorton2D(decrementMorton2DX(code)) !=
                    SpatialCoordinates2D{(coordinateX - 1U) & morton2DMaximumCoordinate, coordinateY} ||
                decodeMorton2D(incrementMorton2DY(code)) !=
                    SpatialCoordinates2D{coordinateX, (coordinateY + 1U) & morton2DMaximumCoordinate} ||
                decodeMorton2D(decrementMorton2DY(code)) !=
                    SpatialCoordinates2D{coordinateX, (coordinateY - 1U) & morton2DMaximumCoordinate}) {
                std::fprintf(stderr, "Morton2D 16-bit boundary step mismatch at (%u, %u)\n", coordinateX, coordinateY);
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] bool verifyTiledAndSwizzle2DHelpers() {
    using namespace derivean::terrain::spatialLayout;
    for (std::uint32_t coordinateY = 0U; coordinateY < 16U; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < 16U; ++coordinateX) {
            if (encodeMorton2DNibble(coordinateX, coordinateY) != encodeMorton2D(coordinateX, coordinateY)) {
                return false;
            }
        }
    }

    constexpr std::uint32_t dimensionX = 131U;
    constexpr std::uint32_t dimensionY = 99U;
    TiledGrid2D<std::uint32_t> tiledGrid{};
    initializeTiledGrid2D(tiledGrid, dimensionX, dimensionY, 0U);
    for (std::uint32_t coordinateY = 0U; coordinateY < dimensionY; ++coordinateY) {
        const std::uint32_t rowBase = encodeTiledRowBase2D(coordinateY, tiledGrid.tileStrideX);
        for (std::uint32_t coordinateX = 0U; coordinateX < dimensionX; ++coordinateX) {
            const std::uint32_t directIndex = encodeTiledIndex2D(coordinateX, coordinateY, tiledGrid.tileStrideX);
            const std::uint32_t hoistedIndex = combineTiledRowBaseAndColumn2D(rowBase, coordinateX);
            if (directIndex != hoistedIndex || decodeTiledIndex2D(directIndex, tiledGrid.tileStrideX) !=
                                                   SpatialCoordinates2D{coordinateX, coordinateY}) {
                std::fprintf(stderr, "TiledLayout2D encode/decode mismatch at (%u, %u)\n", coordinateX, coordinateY);
                return false;
            }
            writeTiledGrid2D(tiledGrid, coordinateX, coordinateY, (coordinateY << 16U) | coordinateX);
        }
    }
    for (std::uint32_t coordinateY = 0U; coordinateY < dimensionY; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < dimensionX; ++coordinateX) {
            if (readTiledGrid2D(tiledGrid, coordinateX, coordinateY) != ((coordinateY << 16U) | coordinateX)) {
                return false;
            }
        }
    }

    constexpr std::uint32_t side = 64U;
    std::vector<std::uint32_t> rowMajor(side * side);
    for (std::uint32_t cellIndex = 0U; cellIndex < rowMajor.size(); ++cellIndex) {
        rowMajor[cellIndex] = cellIndex * 2654435761U;
    }

    std::array<std::uint32_t, side * side> mortonTiledFromBytes{};
    swizzleRowMajorBytesToMortonTiled2D<std::uint32_t, side>(reinterpret_cast<const std::byte*>(rowMajor.data()),
                                                             mortonTiledFromBytes);
    for (std::uint32_t coordinateY = 0U; coordinateY < side; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < side; ++coordinateX) {
            const std::uint32_t tiledIndex = encodeMortonTiledIndex2D(coordinateX, coordinateY);
            if (decodeMortonTiledIndex2D(tiledIndex) != SpatialCoordinates2D{coordinateX, coordinateY} ||
                mortonTiledFromBytes[tiledIndex] != rowMajor[coordinateY * side + coordinateX]) {
                return false;
            }
        }
    }

    MortonGrid2D<std::uint32_t> mortonGrid{};
    initializeMortonGrid2D(mortonGrid, side, 0U);
    swizzleRowMajorToMorton2D<std::uint32_t>(rowMajor, mortonGrid.cells, side);
    std::vector<std::uint32_t> roundTripped(side * side, 0U);
    unswizzleMorton2DToRowMajor<std::uint32_t>(mortonGrid.cells, roundTripped, side);
    if (roundTripped != rowMajor) {
        return false;
    }

    std::array<std::uint32_t, side * side> mortonFromBytes{};
    swizzleRowMajorBytesToMorton2D<std::uint32_t, side>(reinterpret_cast<const std::byte*>(rowMajor.data()),
                                                        mortonFromBytes);
    for (std::size_t cellIndex = 0U; cellIndex < mortonGrid.cells.size(); ++cellIndex) {
        if (mortonFromBytes[cellIndex] != mortonGrid.cells[cellIndex]) {
            return false;
        }
    }
    return true;
}

} // namespace

bool checkSpatialLayout2DBijection() {
    return verifyMorton2DBijectionAndNeighbors() && verifyTiledAndSwizzle2DHelpers();
}

} // namespace derivean::terrain::test
