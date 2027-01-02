#include "spatial-layout/SpatialLayoutTests.hpp"
#include "spatial-layout/TerrainGridParityHelpers.hpp"

#include "sparse-sdf/fn/ColumnContextSpatialEnvelopeHelpers.hpp"
#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"
#include "sparse-sdf/fn/ReprojectPreservedClipmapRings.hpp"
#include "spatial-layout/fn/MortonCode2D.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool floatsBitEqual(float first, float second) noexcept {
    return std::bit_cast<std::uint32_t>(first) == std::bit_cast<std::uint32_t>(second);
}

[[nodiscard]] bool verifyClipmapSlopeAndEnvelopeBitParity() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);

    for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfClipmapRingCount; ++ringIndex) {
        const auto& ring = clipmapState.rings[ringIndex];
        std::array<std::array<std::uint64_t, 2U>, sparseSdf::sparseSdfClipmapRingSide> solidDirtyMasks{};
        for (std::uint32_t rowIndex = 0U; rowIndex < ring.gridSide; ++rowIndex) {
            if ((ringIndex & 1U) == 0U) {
                solidDirtyMasks[rowIndex] = {~0ULL, ~0ULL};
            } else if ((rowIndex % 5U) == 0U || rowIndex == 0U || rowIndex == ring.gridSide - 1U) {
                solidDirtyMasks[rowIndex] = {0xF0F000FF0000FFFFULL, 0x800000000000000FULL};
            }
        }
        std::array<std::array<std::uint64_t, 2U>, sparseSdf::sparseSdfClipmapRingSide> mortonUploadMasks{};
        std::array<std::array<std::uint64_t, 2U>, sparseSdf::sparseSdfClipmapRingSide> referenceUploadMasks{};
        sparseSdf::refineColumnContextRingSlopes(clipmapState, ring, ring.originCellX, ring.originCellZ,
                                                 solidDirtyMasks, mortonUploadMasks);
        refineColumnContextRingSlopesRowMajorReference(referenceState, ring, ring.originCellX, ring.originCellZ,
                                                       solidDirtyMasks, referenceUploadMasks);
        if (mortonUploadMasks != referenceUploadMasks) {
            std::fprintf(stderr, "Clipmap slope upload mask mismatch on ring %u\n", ringIndex);
            return false;
        }
        const std::uint32_t ringTileOffset = sparseSdf::computeColumnContextEnvelopeRingTileOffset(ringIndex);
        for (std::uint32_t wrapZ = 0U; wrapZ < ring.gridSide; ++wrapZ) {
            for (std::uint32_t wrapX = 0U; wrapX < ring.gridSide; ++wrapX) {
                const std::uint32_t rowSlot = ring.bufferBaseCellOffset + wrapZ * ring.gridSide + wrapX;
                const std::uint32_t tileIndex = spatialLayout::encodeMorton2DNibble(wrapX >> 3U, wrapZ >> 3U);
                const std::uint32_t intraCell = ((wrapZ & 7U) << 3U) | (wrapX & 7U);
                const auto& tile = clipmapState.mortonEnvelopeTiles[ringTileOffset + tileIndex];
                if (!floatsBitEqual(clipmapState.cpuCells[rowSlot].elevationAndWater.w,
                                    referenceState.cpuCells[rowSlot].elevationAndWater.w) ||
                    !floatsBitEqual(tile.surfaceElevationsMeters[intraCell],
                                    referenceState.cpuCells[rowSlot].elevationAndWater.x) ||
                    !floatsBitEqual(tile.upwardMarginsMeters[intraCell], referenceState.upwardMarginsMeters[rowSlot]) ||
                    !floatsBitEqual(tile.downwardMarginsMeters[intraCell],
                                    referenceState.downwardMarginsMeters[rowSlot])) {
                    std::fprintf(stderr, "Clipmap slope/margin bit mismatch at ring %u (%u, %u)\n", ringIndex, wrapX,
                                 wrapZ);
                    return false;
                }
            }
        }
    }

    for (int sampleIndex = -80; sampleIndex <= 80; ++sampleIndex) {
        const float centerEast = static_cast<float>(sampleIndex) * 19.3f;
        const float centerSouth = static_cast<float>((sampleIndex * 37) % 97) * 14.7f;
        const float halfExtent = 0.5f + static_cast<float>(std::abs(sampleIndex) % 12) * 8.5f;
        float mortonMinimumElevation = 0.0f;
        float mortonMaximumElevation = 0.0f;
        float mortonUpwardMargin = 0.0f;
        float mortonDownwardMargin = 0.0f;
        float referenceMinimumElevation = 0.0f;
        float referenceMaximumElevation = 0.0f;
        float referenceUpwardMargin = 0.0f;
        float referenceDownwardMargin = 0.0f;
        sparseSdf::queryColumnContextElevationEnvelopeMeters(
            clipmapState, centerEast - halfExtent, centerEast + halfExtent, centerSouth - halfExtent,
            centerSouth + halfExtent, mortonMinimumElevation, mortonMaximumElevation, mortonUpwardMargin,
            mortonDownwardMargin);
        queryColumnContextElevationEnvelopeRowMajorReference(
            clipmapState, referenceState, centerEast - halfExtent, centerEast + halfExtent, centerSouth - halfExtent,
            centerSouth + halfExtent, referenceMinimumElevation, referenceMaximumElevation, referenceUpwardMargin,
            referenceDownwardMargin);
        if (!floatsBitEqual(mortonMinimumElevation, referenceMinimumElevation) ||
            !floatsBitEqual(mortonMaximumElevation, referenceMaximumElevation) ||
            !floatsBitEqual(mortonUpwardMargin, referenceUpwardMargin) ||
            !floatsBitEqual(mortonDownwardMargin, referenceDownwardMargin)) {
            std::fprintf(stderr, "Clipmap envelope query bit mismatch at sample %d\n", sampleIndex);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyClipmapReprojectionBitParity() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);

    constexpr double twistRadians = 0.29;
    const double cosineTwist = std::cos(twistRadians);
    const double sineTwist = std::sin(twistRadians);
    const sparseSdf::PreviousChartFrameBasis previousBasis{
        .eastAxis = {1.0, 0.0, 0.0},
        .upAxis = {0.0, 1.0, 0.0},
        .southAxis = {0.0, 0.0, 1.0},
        .valid = true,
    };
    engine::surfaceExplorer::SurfaceExplorer explorer{};
    explorer.up = {0.0, 1.0, 0.0};
    explorer.east = {cosineTwist, 0.0, sineTwist};
    explorer.south = {-sineTwist, 0.0, cosineTwist};

    std::vector<sparseSdf::GpuColumnContextCell> cellSnapshot(sparseSdf::sparseSdfClipmapCellsPerRing);
    std::vector<sparseSdf::ColumnContextSpatialEnvelopeTile> tileSnapshot(
        sparseSdf::sparseSdfClipmapEnvelopeTilesPerRing);
    std::vector<sparseSdf::DirtyClipmapBufferSpan> dirtySpans;
    constexpr std::uint32_t ringIndex = 2U;
    sparseSdf::detail::reprojectPreservedClipmapRing(clipmapState, ringIndex, -58, -69, previousBasis, explorer,
                                                     6'371'000.0, cellSnapshot, tileSnapshot, dirtySpans);

    const auto& ring = clipmapState.rings[ringIndex];
    const std::uint32_t ringTileOffset = sparseSdf::computeColumnContextEnvelopeRingTileOffset(ringIndex);
    for (std::uint32_t wrapZ = 0U; wrapZ < ring.gridSide; ++wrapZ) {
        for (std::uint32_t wrapX = 0U; wrapX < ring.gridSide; ++wrapX) {
            const std::uint32_t rowSlot = ring.bufferBaseCellOffset + wrapZ * ring.gridSide + wrapX;
            const std::uint32_t tileIndex = spatialLayout::encodeMorton2DNibble(wrapX >> 3U, wrapZ >> 3U);
            const std::uint32_t intraCell = ((wrapZ & 7U) << 3U) | (wrapX & 7U);
            if (!floatsBitEqual(
                    clipmapState.mortonEnvelopeTiles[ringTileOffset + tileIndex].surfaceElevationsMeters[intraCell],
                    clipmapState.cpuCells[rowSlot].elevationAndWater.x)) {
                std::fprintf(stderr, "Clipmap reprojection Morton tile elevation sync mismatch at (%u, %u)\n", wrapX,
                             wrapZ);
                return false;
            }
        }
    }
    return !dirtySpans.empty();
}

} // namespace

bool checkClipmapGridBitParity() {
    return verifyClipmapSlopeAndEnvelopeBitParity() && verifyClipmapReprojectionBitParity();
}

} // namespace derivean::terrain::test
