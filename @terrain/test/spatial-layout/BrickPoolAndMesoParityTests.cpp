#include "spatial-layout/SpatialLayoutTests.hpp"
#include "spatial-layout/TerrainGridParityHelpers.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "sparse-sdf/fn/SparseSdfBrickPoolOperations.hpp"
#include "spatial-layout/fn/CompactMorton3D.hpp"
#include "spatial-layout/fn/SpatialGridOperations.hpp"
#include "spatial-layout/fn/TiledLayout2D.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool doublesBitEqual(double first, double second) noexcept {
    return std::bit_cast<std::uint64_t>(first) == std::bit_cast<std::uint64_t>(second);
}

[[nodiscard]] bool verifySparseSdfBrickStreamingParity() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);

    sparseSdf::SparseSdfBrickPoolState poolState{};
    sparseSdf::resetSparseSdfBrickPool(poolState);
    std::vector<sparseSdf::SparseSdfIndirectionUpdate> indirectionUpdates;
    std::vector<sparseSdf::SparseSdfBrickBakeJob> bakeJobs;

    for (std::uint64_t frameIndex = 1U; frameIndex <= 6U; ++frameIndex) {
        const glm::vec3 observer{static_cast<float>(frameIndex) * 7.5f, 12.0f, -static_cast<float>(frameIndex) * 5.0f};
        sparseSdf::planSparseSdfFrameBrickStreaming(poolState, observer, 5.0f, clipmapState, frameIndex,
                                                    frameIndex == 1U, frameIndex > 1U, indirectionUpdates, bakeJobs);
        for (const auto& update : indirectionUpdates) {
            const std::uint32_t ringIndex =
                update.texelCoordinateAndValue.z / sparseSdf::sparseSdfIndirectionZSliceStride;
            if (ringIndex >= sparseSdf::sparseSdfRingCount) {
                return false;
            }
            const auto& ring = poolState.rings[ringIndex];
            const std::uint32_t wrappedX = update.texelCoordinateAndValue.x;
            const std::uint32_t wrappedY = update.texelCoordinateAndValue.y;
            const std::uint32_t wrappedZ =
                update.texelCoordinateAndValue.z - ringIndex * sparseSdf::sparseSdfIndirectionZSliceStride;
            const std::uint32_t expectedIndex = spatialLayout::encodeMortonTiled4x4x4VerticalFirst3D(
                ring.wrappedMicroBrickMortonLayout, wrappedX, wrappedY, wrappedZ);
            if (ring.slotByWrappedIndex[expectedIndex] != update.texelCoordinateAndValue.w) {
                std::fprintf(stderr, "Sparse SDF indirection Morton-tiled decode mismatch on frame %llu\n",
                             static_cast<unsigned long long>(frameIndex));
                return false;
            }
        }
    }

    // Verify stationary brick-scan skip preserves exact warmed-up state with zero allocations/indirection updates and
    // resumes streaming immediately once the observer moves across a brick boundary.
    sparseSdf::SparseSdfBrickPoolState stationaryPool{};
    sparseSdf::resetSparseSdfBrickPool(stationaryPool);
    const glm::vec3 stationaryObserver{45.0f, 12.0f, -30.0f};
    sparseSdf::planSparseSdfFrameBrickStreaming(stationaryPool, stationaryObserver, 5.0f, clipmapState, 1U, false,
                                                false, indirectionUpdates, bakeJobs);
    if (!stationaryPool.warmedUp || stationaryPool.hasPendingProgressiveBricks || stationaryPool.activeBricks.empty()) {
        std::fprintf(stderr, "Sparse SDF full warm-up failed before stationary scan skip check\n");
        return false;
    }
    const float expectedMinElevation = stationaryPool.activeBricksMinimumElevationMeters;
    const float expectedMaxElevation = stationaryPool.activeBricksMaximumElevationMeters;
    const float expectedMinDistance = stationaryPool.minimumDistanceToActiveBrickMeters;
    const std::size_t expectedActiveCount = stationaryPool.activeBricks.size();
    sparseSdf::planSparseSdfFrameBrickStreaming(stationaryPool, stationaryObserver, 5.0f, clipmapState, 2U, false, true,
                                                indirectionUpdates, bakeJobs);
    if (!indirectionUpdates.empty() || !bakeJobs.empty() || stationaryPool.activeBricks.size() != expectedActiveCount ||
        stationaryPool.activeBricksMinimumElevationMeters != expectedMinElevation ||
        stationaryPool.activeBricksMaximumElevationMeters != expectedMaxElevation ||
        stationaryPool.minimumDistanceToActiveBrickMeters != expectedMinDistance) {
        std::fprintf(stderr, "Sparse SDF stationary scan skip drifted from warmed-up state\n");
        return false;
    }
    const glm::vec3 shiftedObserver{stationaryObserver.x + 12.0f, stationaryObserver.y, stationaryObserver.z};
    sparseSdf::planSparseSdfFrameBrickStreaming(stationaryPool, shiftedObserver, 5.0f, clipmapState, 3U, false, true,
                                                indirectionUpdates, bakeJobs);
    if (indirectionUpdates.empty()) {
        std::fprintf(stderr, "Sparse SDF stationary scan skip failed to wake up after observer shift\n");
        return false;
    }
    return !poolState.activeBricks.empty();
}

[[nodiscard]] bool verifyMesoSeedTiledStencilAndEnvelopeParity() {
    using namespace derivean::terrain::spatialLayout;
    constexpr std::uint32_t seedDimension = meso_evolution::liveMesoSeedGridDimension;
    std::vector<double> rowMajorElevations(seedDimension * seedDimension);
    TiledGrid2D<double> tiledElevations{};
    initializeTiledGrid2D(tiledElevations, seedDimension, seedDimension, 0.0);

    for (std::uint32_t rowIndex = 0U; rowIndex < seedDimension; ++rowIndex) {
        const std::uint32_t tiledRowBase = encodeTiledRowBase2D(rowIndex, tiledElevations.tileStrideX);
        for (std::uint32_t columnIndex = 0U; columnIndex < seedDimension; ++columnIndex) {
            const double elevation = static_cast<double>(evaluateDeterministicHeightMeters(
                static_cast<std::int32_t>(columnIndex), static_cast<std::int32_t>(rowIndex), 100.0f));
            rowMajorElevations[rowIndex * seedDimension + columnIndex] = elevation;
            tiledElevations.cells[combineTiledRowBaseAndColumn2D(tiledRowBase, columnIndex)] = elevation;
        }
    }

    const double inverseDoubleSpacing =
        1.0 / (2.0 * static_cast<double>(meso_evolution::liveMesoSeedGridSpacingMeters));
    double rowMajorSlopeSum = 0.0;
    double tiledSlopeSum = 0.0;
    for (std::uint32_t rowIndex = 0U; rowIndex < seedDimension; ++rowIndex) {
        const std::uint32_t northRow = rowIndex > 0U ? (rowIndex - 1U) : 0U;
        const std::uint32_t southRow = rowIndex + 1U < seedDimension ? (rowIndex + 1U) : (seedDimension - 1U);
        const std::uint32_t centerBase = encodeTiledRowBase2D(rowIndex, tiledElevations.tileStrideX);
        const std::uint32_t northBase = encodeTiledRowBase2D(northRow, tiledElevations.tileStrideX);
        const std::uint32_t southBase = encodeTiledRowBase2D(southRow, tiledElevations.tileStrideX);
        for (std::uint32_t columnIndex = 0U; columnIndex < seedDimension; ++columnIndex) {
            const std::uint32_t westColumn = columnIndex > 0U ? (columnIndex - 1U) : 0U;
            const std::uint32_t eastColumn =
                columnIndex + 1U < seedDimension ? (columnIndex + 1U) : (seedDimension - 1U);
            const double rowSlope = std::hypot((rowMajorElevations[rowIndex * seedDimension + eastColumn] -
                                                rowMajorElevations[rowIndex * seedDimension + westColumn]) *
                                                   inverseDoubleSpacing,
                                               (rowMajorElevations[southRow * seedDimension + columnIndex] -
                                                rowMajorElevations[northRow * seedDimension + columnIndex]) *
                                                   inverseDoubleSpacing);
            const double tiledSlope =
                std::hypot((tiledElevations.cells[combineTiledRowBaseAndColumn2D(centerBase, eastColumn)] -
                            tiledElevations.cells[combineTiledRowBaseAndColumn2D(centerBase, westColumn)]) *
                               inverseDoubleSpacing,
                           (tiledElevations.cells[combineTiledRowBaseAndColumn2D(southBase, columnIndex)] -
                            tiledElevations.cells[combineTiledRowBaseAndColumn2D(northBase, columnIndex)]) *
                               inverseDoubleSpacing);
            if (!doublesBitEqual(rowSlope, tiledSlope)) {
                return false;
            }
            rowMajorSlopeSum += rowSlope;
            tiledSlopeSum += tiledSlope;
        }
    }
    if (!doublesBitEqual(rowMajorSlopeSum, tiledSlopeSum)) {
        return false;
    }

    constexpr std::uint32_t readbackDimension = meso_evolution::liveMesoReadbackDimension;
    std::array<glm::vec4, readbackDimension * readbackDimension> rowMajorReadback{};
    for (std::uint32_t rowIndex = 0U; rowIndex < readbackDimension; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < readbackDimension; ++columnIndex) {
            const float value = evaluateDeterministicHeightMeters(static_cast<std::int32_t>(columnIndex),
                                                                  static_cast<std::int32_t>(rowIndex), 180.0f);
            rowMajorReadback[rowIndex * readbackDimension + columnIndex] = {value - 4.0f, value, value + 6.0f, value};
        }
    }
    std::array<glm::vec4, readbackDimension * readbackDimension> mortonTiledReadback{};
    swizzleRowMajorBytesToMortonTiled2D<glm::vec4, readbackDimension>(
        reinterpret_cast<const std::byte*>(rowMajorReadback.data()), mortonTiledReadback);
    for (std::uint32_t rowIndex = 0U; rowIndex < readbackDimension - 1U; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < readbackDimension - 1U; ++columnIndex) {
            const double rowBlend =
                (static_cast<double>(rowMajorReadback[rowIndex * readbackDimension + columnIndex].w) * 0.7 +
                 static_cast<double>(rowMajorReadback[rowIndex * readbackDimension + columnIndex + 1U].w) * 0.3) *
                    0.6 +
                (static_cast<double>(rowMajorReadback[(rowIndex + 1U) * readbackDimension + columnIndex].w) * 0.7 +
                 static_cast<double>(rowMajorReadback[(rowIndex + 1U) * readbackDimension + columnIndex + 1U].w) *
                     0.3) *
                    0.4;
            const double mortonTiledBlend =
                (static_cast<double>(mortonTiledReadback[encodeMortonTiledIndex2D(columnIndex, rowIndex)].w) * 0.7 +
                 static_cast<double>(mortonTiledReadback[encodeMortonTiledIndex2D(columnIndex + 1U, rowIndex)].w) *
                     0.3) *
                    0.6 +
                (static_cast<double>(mortonTiledReadback[encodeMortonTiledIndex2D(columnIndex, rowIndex + 1U)].w) *
                     0.7 +
                 static_cast<double>(mortonTiledReadback[encodeMortonTiledIndex2D(columnIndex + 1U, rowIndex + 1U)].w) *
                     0.3) *
                    0.4;
            if (!doublesBitEqual(rowBlend, mortonTiledBlend)) {
                return false;
            }
        }
    }
    return true;
}

} // namespace

bool checkBrickPoolAndMesoGridBitParity() {
    return verifySparseSdfBrickStreamingParity() && verifyMesoSeedTiledStencilAndEnvelopeParity();
}

} // namespace derivean::terrain::test
