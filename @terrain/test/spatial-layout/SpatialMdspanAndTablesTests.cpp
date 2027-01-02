#include "spatial-layout/SpatialLayoutTests.hpp"

#include "prismatic-meshlets/fn/BuildStaticPrismaticColumnIndexTable.hpp"
#include "spatial-layout/constant/MortonLookupTables.hpp"
#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"
#include "spatial-layout/fn/MortonCode3D.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"
#include "spatial-layout/fn/SpatialMdspanViews.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <span>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool verifyConstevalMortonAndPrismaticTables() {
    using namespace derivean::terrain::spatialLayout;
    for (std::uint32_t coordinate = 0U; coordinate < 256U; ++coordinate) {
        if (static_cast<std::uint32_t>(morton2DDilatedByteTable[coordinate]) != dilateBits2D(coordinate) ||
            morton3DDilatedByteTable[coordinate] != dilateBits3D(coordinate) ||
            (coordinate < 16U &&
             static_cast<std::uint32_t>(morton2DDilatedNibbleTable[coordinate]) != dilateBits2D(coordinate)) ||
            (coordinate < 8U && morton3DShiftedSmallYTable[coordinate] != (dilateBits3D(coordinate) << 1U))) {
            return false;
        }
    }

    for (std::uint32_t coordinateY = 0U; coordinateY < 64U; ++coordinateY) {
        for (std::uint32_t coordinateX = 0U; coordinateX < 64U; ++coordinateX) {
            const std::uint32_t directCode = encodeMorton2D(coordinateX, coordinateY);
            if (encodeMorton2DByteLookup(coordinateX, coordinateY) != directCode ||
                decodeMorton2DLookup(directCode) != SpatialCoordinates2D{coordinateX, coordinateY}) {
                return false;
            }
        }
    }
    for (std::uint32_t coordinate = 0U; coordinate <= morton3DMaximumCoordinate; coordinate += 17U) {
        if (dilateBits3DLookup(coordinate) != dilateBits3D(coordinate)) {
            return false;
        }
    }
    if (dilateBits2DLookup(0xA5C3U) != dilateBits2D(0xA5C3U) ||
        encodeMorton3DByteLookup(37U, 19U, 141U) != encodeMorton3D(37U, 19U, 141U)) {
        return false;
    }

    const auto& prismaticIndices = prismaticMeshlets::staticPrismaticColumnIndexTable;
    if (prismaticIndices.size() != prismaticMeshlets::prismaticColumnTotalIndexCount ||
        (prismaticIndices.size() % 3U) != 0U) {
        return false;
    }
    for (std::size_t triangleStart = 0U; triangleStart < prismaticIndices.size(); triangleStart += 3U) {
        const std::uint16_t first = prismaticIndices[triangleStart];
        const std::uint16_t second = prismaticIndices[triangleStart + 1U];
        const std::uint16_t third = prismaticIndices[triangleStart + 2U];
        if (first >= prismaticMeshlets::prismaticColumnTotalVertexCount ||
            second >= prismaticMeshlets::prismaticColumnTotalVertexCount ||
            third >= prismaticMeshlets::prismaticColumnTotalVertexCount || first == second || second == third ||
            first == third) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifySpatialMdspanBitExactParity() {
    using namespace derivean::terrain::spatialLayout;
    MortonGrid2D<std::uint32_t> mortonGrid2D{};
    initializeMortonGrid2D(mortonGrid2D, 64U, 0U);
    auto mortonView2D = makeMortonMdspan(mortonGrid2D);
    if (!mortonView2D.mapping().is_unique() || !mortonView2D.mapping().is_exhaustive() ||
        mortonView2D.mapping().is_strided() || mortonView2D.mapping().required_span_size() != 64U * 64U) {
        return false;
    }
    for (std::uint32_t rowIndex = 0U; rowIndex < 64U; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < 64U; ++columnIndex) {
            const std::uint32_t expected = (rowIndex << 16U) | columnIndex;
            mortonView2D[rowIndex, columnIndex] = expected;
            if (readMortonGrid2D(mortonGrid2D, columnIndex, rowIndex) != expected) {
                return false;
            }
        }
    }

    MortonGrid3D<std::uint32_t> mortonGrid3D{};
    initializeMortonGrid3D(mortonGrid3D, 64U, 32U, 64U, 0U);
    auto mortonView3D = makeMortonMdspan(mortonGrid3D);
    if (!mortonView3D.mapping().is_unique() || !mortonView3D.mapping().is_exhaustive() ||
        mortonView3D.mapping().required_span_size() != 64U * 32U * 64U) {
        return false;
    }
    for (std::uint32_t depthIndex = 0U; depthIndex < 64U; depthIndex += 3U) {
        for (std::uint32_t rowIndex = 0U; rowIndex < 32U; rowIndex += 3U) {
            for (std::uint32_t columnIndex = 0U; columnIndex < 64U; columnIndex += 3U) {
                const std::uint32_t expected = (depthIndex << 16U) | (rowIndex << 8U) | columnIndex;
                mortonView3D[depthIndex, rowIndex, columnIndex] = expected;
                if (readMortonGrid3D(mortonGrid3D, columnIndex, rowIndex, depthIndex) != expected) {
                    return false;
                }
            }
        }
    }

    TiledGrid2D<std::uint32_t> tiledGrid{};
    initializeTiledGrid2D(tiledGrid, 131U, 99U, 0U);
    auto tiledView = makeHybridTiledMdspan(tiledGrid);
    if (!tiledView.mapping().is_unique() || tiledView.mapping().is_exhaustive() ||
        tiledView.mapping().required_span_size() != tiledGrid.cells.size()) {
        return false;
    }
    for (std::uint32_t rowIndex = 0U; rowIndex < 99U; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < 131U; ++columnIndex) {
            const std::uint32_t expected = (rowIndex << 16U) | columnIndex;
            tiledView[rowIndex, columnIndex] = expected;
            if (readTiledGrid2D(tiledGrid, columnIndex, rowIndex) != expected) {
                return false;
            }
        }
    }

    std::vector<std::uint32_t> mortonTiledStorage(128U * 128U, 0U);
    auto mortonTiledView = makeMortonTiledMdspan<8U>(std::span<std::uint32_t>(mortonTiledStorage), 128U, 128U);
    if (!mortonTiledView.mapping().is_exhaustive()) {
        return false;
    }
    for (std::uint32_t rowIndex = 0U; rowIndex < 128U; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < 128U; ++columnIndex) {
            const std::uint32_t expected = (rowIndex << 10U) | columnIndex;
            mortonTiledView[rowIndex, columnIndex] = expected;
            if (mortonTiledStorage[encodeMortonTiledIndex2D(columnIndex, rowIndex)] != expected) {
                return false;
            }
        }
    }

    std::vector<std::uint32_t> brick4Storage(64U * 32U * 64U, 0U);
    auto brick4View = makeHybridTiledMdspan3D<4U>(std::span<std::uint32_t>(brick4Storage), 64U, 32U, 64U);
    const CompactMorton3DLayoutDescriptor microBrickLayout = makeCompactMorton3DLayoutDescriptor(16U, 8U, 16U);
    for (std::uint32_t depthIndex = 0U; depthIndex < 64U; depthIndex += 5U) {
        for (std::uint32_t rowIndex = 0U; rowIndex < 32U; rowIndex += 3U) {
            for (std::uint32_t columnIndex = 0U; columnIndex < 64U; columnIndex += 5U) {
                const std::uint32_t expected = (depthIndex << 16U) | (rowIndex << 8U) | columnIndex;
                brick4View[depthIndex, rowIndex, columnIndex] = expected;
                if (brick4Storage[encodeMortonTiled4x4x4VerticalFirst3D(microBrickLayout, columnIndex, rowIndex,
                                                                        depthIndex)] != expected) {
                    return false;
                }
            }
        }
    }

    std::vector<std::uint8_t> brick8Visited(32U * 32U * 32U, 0U);
    auto brick8View = makeHybridTiledMdspan3D<8U>(std::span<std::uint8_t>(brick8Visited), 32U, 32U, 32U);
    if (!brick8View.mapping().is_exhaustive() || brick8View.mapping().required_span_size() != 32U * 32U * 32U) {
        return false;
    }
    for (std::uint32_t depthIndex = 0U; depthIndex < 32U; ++depthIndex) {
        for (std::uint32_t rowIndex = 0U; rowIndex < 32U; ++rowIndex) {
            for (std::uint32_t columnIndex = 0U; columnIndex < 32U; ++columnIndex) {
                std::uint8_t& slot = brick8View[depthIndex, rowIndex, columnIndex];
                if (slot != 0U) {
                    return false;
                }
                slot = 1U;
            }
        }
    }
    return true;
}

template <typename IndexReader>
[[nodiscard]] double measureSweep2DMilliseconds(std::uint32_t side, std::uint32_t iterations, IndexReader reader,
                                                double& sumOut) noexcept {
    const auto start = std::chrono::steady_clock::now();
    double sum = 0.0;
    for (std::uint32_t pass = 0U; pass < iterations; ++pass) {
        for (std::uint32_t rowIndex = 0U; rowIndex < side; ++rowIndex) {
            for (std::uint32_t columnIndex = 0U; columnIndex < side; ++columnIndex) {
                sum += reader(rowIndex, columnIndex);
            }
        }
    }
    sumOut = sum;
    return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count();
}

[[nodiscard]] bool runMdspanZeroOverheadBenchmark() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t side = 128U;
    std::vector<float> storage(side * side, 0.0f);
    for (std::uint32_t rowIndex = 0U; rowIndex < side; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < side; ++columnIndex) {
            storage[encodeMortonTiledIndex2D(columnIndex, rowIndex)] =
                static_cast<float>((rowIndex * 13U + columnIndex * 7U) & 255U) * 0.25f;
        }
    }
    const auto mdspanView = makeMortonTiledMdspan<8U>(std::span<const float>(storage), side, side);
    double manualSum = 0.0;
    double mdspanSum = 0.0;
    const double manualMilliseconds = measureSweep2DMilliseconds(
        side, 400U,
        [&](std::uint32_t row, std::uint32_t column) noexcept {
            return storage[encodeMortonTiledIndex2D(column, row)];
        },
        manualSum);
    const double mdspanMilliseconds = measureSweep2DMilliseconds(
        side, 400U,
        [&](std::uint32_t row, std::uint32_t column) noexcept {
            return mdspanView[row, column];
        },
        mdspanSum);
    double bitDilateChecksum = 0.0;
    double lookupChecksum = 0.0;
    const double bitDilateMilliseconds = measureSweep2DMilliseconds(
        256U, 300U,
        [](std::uint32_t row, std::uint32_t column) noexcept {
            return static_cast<double>(encodeMorton2D(column, row));
        },
        bitDilateChecksum);
    const double lookupMilliseconds = measureSweep2DMilliseconds(
        256U, 300U,
        [](std::uint32_t row, std::uint32_t column) noexcept {
            return static_cast<double>(encodeMorton2DByteLookup(column, row));
        },
        lookupChecksum);
    std::printf("[spatial-mdspan] 128x128 8x8-MortonTiled sweep (400 passes) | manual=%.3f ms mdspan=%.3f ms "
                "ratio=%.2fx\n",
                manualMilliseconds, mdspanMilliseconds,
                manualMilliseconds > 0.0 ? (mdspanMilliseconds / manualMilliseconds) : 1.0);
    std::printf("[spatial-consteval] 256x256 Morton2D encode (300 passes) | shiftMask=%.3f ms rodataLookup=%.3f ms "
                "speedup=%.2fx\n",
                bitDilateMilliseconds, lookupMilliseconds,
                lookupMilliseconds > 0.0 ? (bitDilateMilliseconds / lookupMilliseconds) : 1.0);
    return manualSum == mdspanSum && bitDilateChecksum == lookupChecksum;
}

} // namespace

bool checkSpatialMdspanAndConstevalTables() {
    return verifyConstevalMortonAndPrismaticTables() && verifySpatialMdspanBitExactParity() &&
           runMdspanZeroOverheadBenchmark();
}

} // namespace derivean::terrain::test
