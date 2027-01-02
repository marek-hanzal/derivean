#include "spatial-layout/SpatialLayoutBenchmarkHelpers.hpp"
#include "spatial-layout/SpatialLayoutTests.hpp"
#include "spatial-layout/TerrainGridParityHelpers.hpp"

#include "sparse-sdf/fn/QueryColumnContextClipmapEnvelope.hpp"
#include "sparse-sdf/fn/RefineColumnContextClipmapSlope.hpp"

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::terrain::test {
namespace {

[[nodiscard]] bool benchmarkProductionClipmapEnvelopes() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);

    struct FootprintQuery {
        float minimumEastMeters = 0.0f;
        float maximumEastMeters = 0.0f;
        float minimumSouthMeters = 0.0f;
        float maximumSouthMeters = 0.0f;
    };

    std::vector<FootprintQuery> queries;
    queries.reserve(18000U);
    for (std::uint32_t stepIndex = 0U; stepIndex < 2000U; ++stepIndex) {
        const std::uint32_t cellOffsetX = (stepIndex * 17U) % 86U;
        const std::uint32_t cellOffsetZ = (stepIndex * 31U) % 86U;
        const float spanCells = (stepIndex % 4U == 0U) ? 24.0f : ((stepIndex % 2U == 0U) ? 12.0f : 4.0f);
        for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfClipmapRingCount; ++ringIndex) {
            const auto& ring = clipmapState.rings[ringIndex];
            const float spacing = ring.cellSpacingMeters;
            const float eastMeters =
                static_cast<float>(ring.originCellX + static_cast<std::int32_t>(cellOffsetX + 4U)) * spacing;
            const float southMeters =
                static_cast<float>(ring.originCellZ + static_cast<std::int32_t>(cellOffsetZ + 4U)) * spacing;
            queries.push_back(FootprintQuery{
                .minimumEastMeters = eastMeters,
                .maximumEastMeters = eastMeters + spanCells * spacing,
                .minimumSouthMeters = southMeters,
                .maximumSouthMeters = southMeters + spanCells * spacing,
            });
        }
    }

    double rowMajorChecksum = 0.0;
    const double rowMajorMilliseconds = measureMedianMilliseconds([&]() {
        double accumulator = 0.0;
        for (const FootprintQuery& query : queries) {
            float minimumElevation = 0.0f;
            float maximumElevation = 0.0f;
            float upwardMargin = 0.0f;
            float downwardMargin = 0.0f;
            queryColumnContextElevationEnvelopeRowMajorReference(clipmapState, referenceState, query.minimumEastMeters,
                                                                 query.maximumEastMeters, query.minimumSouthMeters,
                                                                 query.maximumSouthMeters, minimumElevation,
                                                                 maximumElevation, upwardMargin, downwardMargin);
            accumulator += static_cast<double>(minimumElevation + maximumElevation + upwardMargin + downwardMargin);
        }
        rowMajorChecksum = accumulator;
        return accumulator;
    });

    double mortonTiledChecksum = 0.0;
    const double mortonTiledMilliseconds = measureMedianMilliseconds([&]() {
        double accumulator = 0.0;
        for (const FootprintQuery& query : queries) {
            float minimumElevation = 0.0f;
            float maximumElevation = 0.0f;
            float upwardMargin = 0.0f;
            float downwardMargin = 0.0f;
            sparseSdf::queryColumnContextElevationEnvelopeMeters(
                clipmapState, query.minimumEastMeters, query.maximumEastMeters, query.minimumSouthMeters,
                query.maximumSouthMeters, minimumElevation, maximumElevation, upwardMargin, downwardMargin);
            accumulator += static_cast<double>(minimumElevation + maximumElevation + upwardMargin + downwardMargin);
        }
        mortonTiledChecksum = accumulator;
        return accumulator;
    });

    std::printf("  [Bench 1] Clipmap 9-Ring 2D Envelope Queries (%zu queries): row-major=%.3f ms | "
                "morton-tiled-8x8=%.3f ms | speedup=%.2fx\n",
                queries.size(), rowMajorMilliseconds, mortonTiledMilliseconds,
                rowMajorMilliseconds / std::max(mortonTiledMilliseconds, 1.0e-6));
    return rowMajorChecksum == mortonTiledChecksum;
}

[[nodiscard]] bool benchmarkProductionClipmapSlopesAndSkySlab() {
    sparseSdf::ColumnContextClipmapState clipmapState{};
    RowMajorClipmapReferenceState referenceState{};
    populateSyntheticClipmapFixture(clipmapState, referenceState);
    std::array<std::array<std::uint64_t, 2U>, sparseSdf::sparseSdfClipmapRingSide> fullDirtyMasks{};
    fullDirtyMasks.fill({~0ULL, ~0ULL});
    std::array<std::array<std::uint64_t, 2U>, sparseSdf::sparseSdfClipmapRingSide> uploadMasks{};

    constexpr std::uint32_t skySlabQueries = 4000U;
    double rowMajorSlabChecksum = 0.0;
    const double rowMajorSlabMilliseconds = measureMedianMilliseconds([&]() {
        double accumulator = 0.0;
        for (std::uint32_t queryIndex = 0U; queryIndex < skySlabQueries; ++queryIndex) {
            const float offset = static_cast<float>(queryIndex % 41U) * 1.25f - 25.0f;
            float minimumElevation = 0.0f;
            float maximumElevation = 0.0f;
            float upwardMargin = 0.0f;
            float downwardMargin = 0.0f;
            queryColumnContextElevationEnvelopeRowMajorReference(
                clipmapState, referenceState, offset - 158.0f, offset + 158.0f, -offset - 158.0f, -offset + 158.0f,
                minimumElevation, maximumElevation, upwardMargin, downwardMargin);
            accumulator += static_cast<double>(minimumElevation + maximumElevation + upwardMargin + downwardMargin);
        }
        rowMajorSlabChecksum = accumulator;
        return accumulator;
    });

    double mortonSlabChecksum = 0.0;
    const double mortonSlabMilliseconds = measureMedianMilliseconds([&]() {
        double accumulator = 0.0;
        for (std::uint32_t queryIndex = 0U; queryIndex < skySlabQueries; ++queryIndex) {
            const float offset = static_cast<float>(queryIndex % 41U) * 1.25f - 25.0f;
            float minimumElevation = 0.0f;
            float maximumElevation = 0.0f;
            float upwardMargin = 0.0f;
            float downwardMargin = 0.0f;
            sparseSdf::queryColumnContextElevationEnvelopeMeters(clipmapState, offset - 158.0f, offset + 158.0f,
                                                                 -offset - 158.0f, -offset + 158.0f, minimumElevation,
                                                                 maximumElevation, upwardMargin, downwardMargin);
            accumulator += static_cast<double>(minimumElevation + maximumElevation + upwardMargin + downwardMargin);
        }
        mortonSlabChecksum = accumulator;
        return accumulator;
    });

    std::printf("  [Bench 2] Clipmap Band A Sky-Slab Envelope (316m x 316m, %u queries): row-major=%.3f ms | "
                "morton-tiled-8x8=%.3f ms | speedup=%.2fx\n",
                skySlabQueries, rowMajorSlabMilliseconds, mortonSlabMilliseconds,
                rowMajorSlabMilliseconds / std::max(mortonSlabMilliseconds, 1.0e-6));

    constexpr std::uint32_t slopePasses = 4U;
    const double rowMajorSlopeMilliseconds = measureMedianMilliseconds([&]() {
        for (std::uint32_t passIndex = 0U; passIndex < slopePasses; ++passIndex) {
            for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfClipmapRingCount; ++ringIndex) {
                const auto& ring = clipmapState.rings[ringIndex];
                refineColumnContextRingSlopesRowMajorReference(referenceState, ring, ring.originCellX, ring.originCellZ,
                                                               fullDirtyMasks, uploadMasks);
            }
        }
        return referenceState.cpuCells[0U].elevationAndWater.w;
    });

    const double mortonSlopeMilliseconds = measureMedianMilliseconds([&]() {
        for (std::uint32_t passIndex = 0U; passIndex < slopePasses; ++passIndex) {
            for (std::uint32_t ringIndex = 0U; ringIndex < sparseSdf::sparseSdfClipmapRingCount; ++ringIndex) {
                const auto& ring = clipmapState.rings[ringIndex];
                sparseSdf::refineColumnContextRingSlopes(clipmapState, ring, ring.originCellX, ring.originCellZ,
                                                         fullDirtyMasks, uploadMasks);
            }
        }
        return clipmapState.cpuCells[0U].elevationAndWater.w;
    });

    std::printf("  [Bench 3] Clipmap 4-Neighbor Slope Stencil (9x128x128 x %u, hypot-bound): row-major=%.3f ms | "
                "morton-tiled-8x8=%.3f ms | speedup=%.2fx\n",
                slopePasses, rowMajorSlopeMilliseconds, mortonSlopeMilliseconds,
                rowMajorSlopeMilliseconds / std::max(mortonSlopeMilliseconds, 1.0e-6));
    return (rowMajorSlabChecksum == mortonSlabChecksum) &&
           (clipmapState.cpuCells[0U].elevationAndWater.w == referenceState.cpuCells[0U].elevationAndWater.w);
}

} // namespace

bool runClipmapSpatialBenchmarks() {
    return benchmarkProductionClipmapEnvelopes() && benchmarkProductionClipmapSlopesAndSkySlab();
}

} // namespace derivean::terrain::test
