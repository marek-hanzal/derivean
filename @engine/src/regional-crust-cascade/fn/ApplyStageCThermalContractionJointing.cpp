#include "regional-crust-cascade/fn/ApplyStageCThermalContractionJointing.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
// World-fixed 4 Stage C cells (~8.0 m mean polygonal cooling-crust diameter, 2-12 m slabs); divides both 256 and 24.
constexpr std::int64_t voronoiBlockCells = 4;
constexpr std::uint32_t tileBlockSpan = sideCells / static_cast<std::uint32_t>(voronoiBlockCells);
constexpr std::uint32_t nucleusGridSide = tileBlockSpan + 2U;

struct CoolingPolygonNucleus {
    float globalCellX = 0.0f;
    float globalCellY = 0.0f;
    float slabStepOffset = 0.0f;
};

[[nodiscard]] inline std::int64_t floorDividePositive(std::int64_t numerator, std::int64_t divisor) noexcept {
    const std::int64_t quotient = numerator / divisor;
    const std::int64_t remainder = numerator % divisor;
    return remainder < 0 ? (quotient - 1) : quotient;
}

} // namespace

void applyStageCThermalContractionJointing(std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV, RegionalCrustTile& tileInOut,
                                           core::WorkQueue* workQueue) {
    if (tileInOut.isTriviallyFlat || tileInOut.intactElevationMeters.size() != totalCells ||
        tileInOut.granularThicknessMeters.size() != totalCells || tileInOut.elevationMeters.size() != totalCells ||
        cellSpacingMetersU.size() != totalCells || cellSpacingMetersV.size() != totalCells) {
        return;
    }

    const float maximumContractionRatio =
        std::max({tileInOut.cornerThermalContractionRatio[0U], tileInOut.cornerThermalContractionRatio[1U],
                  tileInOut.cornerThermalContractionRatio[2U], tileInOut.cornerThermalContractionRatio[3U]});
    if (!(maximumContractionRatio > 0.5f)) {
        return;
    }

    const std::int64_t tileGlobalOriginColumn =
        static_cast<std::int64_t>(tileInOut.key.tileX) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::int64_t tileGlobalOriginRow =
        static_cast<std::int64_t>(tileInOut.key.tileY) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::int64_t originBlockX = floorDividePositive(tileGlobalOriginColumn, voronoiBlockCells) - 1;
    const std::int64_t originBlockY = floorDividePositive(tileGlobalOriginRow, voronoiBlockCells) - 1;

    const std::uint64_t faceSeed = tileInOut.outcropRandomSeed ^
                                   (static_cast<std::uint64_t>(tileInOut.key.faceIndex + 1U) * 0xBF58476D1CE4E5B9ULL);

    // Precompute exact world-fixed Voronoi nuclei once across the tile + 1-block guard ring (< 0.05 ms).
    std::vector<CoolingPolygonNucleus> nuclei(static_cast<std::size_t>(nucleusGridSide) * nucleusGridSide);
    for (std::uint32_t localBlockY = 0U; localBlockY < nucleusGridSide; ++localBlockY) {
        const std::int64_t globalBlockY = originBlockY + static_cast<std::int64_t>(localBlockY);
        const std::size_t rowOffset = static_cast<std::size_t>(localBlockY) * nucleusGridSide;
        for (std::uint32_t localBlockX = 0U; localBlockX < nucleusGridSide; ++localBlockX) {
            const std::int64_t globalBlockX = originBlockX + static_cast<std::int64_t>(localBlockX);
            const std::uint64_t blockKey = faceSeed ^
                                           (static_cast<std::uint64_t>(globalBlockX) * 0x9E3779B97F4A7C15ULL) ^
                                           (static_cast<std::uint64_t>(globalBlockY) * 0x94D049BB133111EBULL);
            const std::uint64_t hash0 = advanceOutcropSplitMix64(blockKey);
            const std::uint64_t hash1 = advanceOutcropSplitMix64(hash0);
            const std::uint64_t hash2 = advanceOutcropSplitMix64(hash1);
            const float jitterX = 0.14f + 0.72f * outcropHashToUnitFloat(hash0);
            const float jitterY = 0.14f + 0.72f * outcropHashToUnitFloat(hash1);
            const float slabOffset = 2.0f * outcropHashToUnitFloat(hash2) - 1.0f;
            nuclei[rowOffset + localBlockX] = CoolingPolygonNucleus{
                .globalCellX = static_cast<float>(globalBlockX * voronoiBlockCells) +
                               jitterX * static_cast<float>(voronoiBlockCells),
                .globalCellY = static_cast<float>(globalBlockY * voronoiBlockCells) +
                               jitterY * static_cast<float>(voronoiBlockCells),
                .slabStepOffset = slabOffset,
            };
        }
    }

    const bool hasFluidGrid = tileInOut.emplacedFluidThicknessMeters.size() == totalCells;
    const auto& cornerRatios = tileInOut.cornerThermalContractionRatio;

    constexpr std::uint32_t rowsPerBatch = 16U;
    const std::size_t batchCount = (static_cast<std::size_t>(sideCells) + rowsPerBatch - 1U) / rowsPerBatch;
    const auto processBatch = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const float coreFractionY = (static_cast<float>(row) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                                        static_cast<float>(regionalTileCoreSideCells);
            const std::int64_t globalRow = tileGlobalOriginRow + static_cast<std::int64_t>(row);
            const float cellCenterY = static_cast<float>(globalRow) + 0.5f;
            const std::uint32_t centerBlockY =
                static_cast<std::uint32_t>(floorDividePositive(globalRow, voronoiBlockCells) - originBlockY);
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;

            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const float coreFractionX =
                    (static_cast<float>(column) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                    static_cast<float>(regionalTileCoreSideCells);
                const float localContraction =
                    std::max(0.0f, (1.0f - coreFractionX) * (1.0f - coreFractionY) * cornerRatios[0U] +
                                       coreFractionX * (1.0f - coreFractionY) * cornerRatios[1U] +
                                       (1.0f - coreFractionX) * coreFractionY * cornerRatios[2U] +
                                       coreFractionX * coreFractionY * cornerRatios[3U]);
                const float contractionActivity = smoothRampZeroOne(localContraction, 0.5f, 4.0f);
                if (!(contractionActivity > 1.0e-4f)) {
                    continue;
                }
                const float moltenSuppression =
                    hasFluidGrid
                        ? (1.0f - smoothRampZeroOne(tileInOut.emplacedFluidThicknessMeters[cellIndex], 0.02f, 0.20f))
                        : 1.0f;
                const float bedrockExposure =
                    std::exp(-std::max(tileInOut.granularThicknessMeters[cellIndex], 0.0f) / 1.8f);
                const float competence = std::clamp(tileInOut.caprockCompetence[cellIndex], 0.10f, 1.0f);
                const float fractureActivity =
                    contractionActivity * moltenSuppression * bedrockExposure * (0.45f + 0.55f * competence);
                if (!(fractureActivity > 1.0e-4f)) {
                    continue;
                }

                const std::int64_t globalColumn = tileGlobalOriginColumn + static_cast<std::int64_t>(column);
                const float cellCenterX = static_cast<float>(globalColumn) + 0.5f;
                const std::uint32_t centerBlockX =
                    static_cast<std::uint32_t>(floorDividePositive(globalColumn, voronoiBlockCells) - originBlockX);

                float nearestDistanceSquared = std::numeric_limits<float>::infinity();
                float secondDistanceSquared = std::numeric_limits<float>::infinity();
                CoolingPolygonNucleus nearestNucleus{};
                CoolingPolygonNucleus secondNucleus{};
                for (int offsetY = -1; offsetY <= 1; ++offsetY) {
                    const std::size_t nucleusRowOffset =
                        static_cast<std::size_t>(static_cast<int>(centerBlockY) + offsetY) * nucleusGridSide;
                    for (int offsetX = -1; offsetX <= 1; ++offsetX) {
                        const auto& candidate =
                            nuclei[nucleusRowOffset +
                                   static_cast<std::size_t>(static_cast<int>(centerBlockX) + offsetX)];
                        const float deltaX = cellCenterX - candidate.globalCellX;
                        const float deltaY = cellCenterY - candidate.globalCellY;
                        const float distanceSquared = deltaX * deltaX + deltaY * deltaY;
                        if (distanceSquared < nearestDistanceSquared) {
                            secondDistanceSquared = nearestDistanceSquared;
                            secondNucleus = nearestNucleus;
                            nearestDistanceSquared = distanceSquared;
                            nearestNucleus = candidate;
                        } else if (distanceSquared < secondDistanceSquared) {
                            secondDistanceSquared = distanceSquared;
                            secondNucleus = candidate;
                        }
                    }
                }

                // Exact perpendicular distance to straight Voronoi cooling-joint bisector (Budkewitsch & Robin 1994).
                const float nucleusSeparation =
                    std::max(std::hypot(secondNucleus.globalCellX - nearestNucleus.globalCellX,
                                        secondNucleus.globalCellY - nearestNucleus.globalCellY),
                             1.0e-3f);
                const float edgeDistanceCells =
                    0.5f * std::max(0.0f, secondDistanceSquared - nearestDistanceSquared) / nucleusSeparation;
                const float cellSpacingMeters = 0.5f * (cellSpacingMetersU[cellIndex] + cellSpacingMetersV[cellIndex]);
                const float edgeDistanceMeters = edgeDistanceCells * cellSpacingMeters;

                const float damage = std::clamp(tileInOut.rockDamage[cellIndex], 0.0f, 1.0f);
                const float notchProfile = 1.0f - smoothRampZeroOne(edgeDistanceMeters, 0.0f, 1.85f);
                const float crackIncisionMeters = fractureActivity * (0.48f + 0.52f * damage) * notchProfile;
                const float spallRubbleMeters = 0.35f * crackIncisionMeters;
                const float slabStepMeters =
                    fractureActivity * (0.22f + 0.34f * damage) * (1.0f - notchProfile) * nearestNucleus.slabStepOffset;

                tileInOut.intactElevationMeters[cellIndex] += slabStepMeters - crackIncisionMeters;
                tileInOut.granularThicknessMeters[cellIndex] += spallRubbleMeters;
                tileInOut.elevationMeters[cellIndex] += slabStepMeters - (crackIncisionMeters - spallRubbleMeters);
                tileInOut.exhumationDepthMeters[cellIndex] += crackIncisionMeters;
                tileInOut.rockDamage[cellIndex] =
                    std::clamp(damage + 0.28f * fractureActivity * notchProfile * (1.0f - damage), 0.0f, 1.0f);
            }
        }
    };

    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, processBatch);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            processBatch(batchIndex);
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
