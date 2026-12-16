// Cohesive single-owner Stage C multi-scale Voronoi thermal-contraction jointing (~430 lines): derives physical
// cooling-joint spacing in [4, 24] m from EOS cohesion, competence, quenched crust, damage, and stress-relieved
// overstress across three world-fixed incommensurate Voronoi octaves with exact tile-boundary continuity.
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
constexpr std::size_t fractureOctaveCount = 3U;
constexpr float minimumJointSpacingMeters = 4.0f;
constexpr float mediumJointSpacingMeters = 10.0f;
constexpr float maximumJointSpacingMeters = 24.0f;

struct FractureOctaveConfiguration {
    std::int64_t blockCells = 2;
    std::uint64_t domainSalt = 0U;
};

// Three world-fixed incommensurate Voronoi fracture octaves (~4 m quenched, ~10 m medium, ~24 m massive bedrock)
// with independent SplitMix64 domain salts so nuclei never stack across scales and tile seams stay exact.
constexpr std::array<FractureOctaveConfiguration, fractureOctaveCount> fractureOctaveConfigurations{{
    {.blockCells = 2, .domainSalt = 0xD1B54A32D192ED03ULL},
    {.blockCells = 5, .domainSalt = 0xA24BAED4963EE407ULL},
    {.blockCells = 12, .domainSalt = 0x6C62272E07BB0142ULL},
}};

struct CoolingPolygonNucleus {
    float offsetWithinBlockCellsX;
    float offsetWithinBlockCellsY;
    float slabStepOffset;
};

struct FractureOctaveGrid {
    float blockCellsFloat;
    std::uint32_t gridWidthX;
    std::uint32_t gridHeightY;
    std::int64_t originBlockX;
    std::int64_t originBlockY;
    std::size_t nucleiOffset;
    std::array<std::uint16_t, sideCells> columnCenterBlockLocalX;
    std::array<float, sideCells> columnCellWithinBlockX;
    std::array<std::uint16_t, sideCells> rowCenterBlockLocalY;
    std::array<float, sideCells> rowCellWithinBlockY;
};

// Per-row cached 3x3 Voronoi block neighborhood (reused across all blockCells consecutive columns in the same block).
struct CachedOctaveNeighborhood {
    std::array<float, 9U> positionX;
    std::array<float, 9U> deltaY;
    std::array<float, 9U> deltaYSquared;
    std::array<float, 9U> slabStepOffset;
};

struct OctaveJointSample {
    float notchProfile = 0.0f;
    float slabStepOffset = 0.0f;
};

[[nodiscard]] inline std::int64_t floorDividePositive(std::int64_t numerator, std::int64_t divisor) noexcept {
    const std::int64_t quotient = numerator / divisor;
    const std::int64_t remainder = numerator % divisor;
    return remainder < 0 ? (quotient - 1) : quotient;
}

// Inline 5-term artanh series for ln(ratio) on ratio in [1.0, 2.5] (< 1.2e-5 error, exact 0 at 1.0, zero libm calls).
[[nodiscard]] inline float approximateNaturalLogUnitBand(float ratio) noexcept {
    const float artanhArgument = (ratio - 1.0f) / (ratio + 1.0f);
    const float squared = artanhArgument * artanhArgument;
    const float series =
        1.0f + squared * ((1.0f / 3.0f) + squared * ((1.0f / 5.0f) + squared * ((1.0f / 7.0f) + squared / 9.0f)));
    return 2.0f * artanhArgument * series;
}

void prepareFractureOctaveLayout(std::int64_t tileGlobalOriginColumn, std::int64_t tileGlobalOriginRow,
                                 std::int64_t blockCells, std::size_t& totalNucleiInOut,
                                 FractureOctaveGrid& gridOut) noexcept {
    gridOut.blockCellsFloat = static_cast<float>(blockCells);
    const std::int64_t minimumBlockX = floorDividePositive(tileGlobalOriginColumn, blockCells);
    const std::int64_t maximumBlockX =
        floorDividePositive(tileGlobalOriginColumn + static_cast<std::int64_t>(sideCells) - 1, blockCells);
    const std::int64_t minimumBlockY = floorDividePositive(tileGlobalOriginRow, blockCells);
    const std::int64_t maximumBlockY =
        floorDividePositive(tileGlobalOriginRow + static_cast<std::int64_t>(sideCells) - 1, blockCells);
    gridOut.originBlockX = minimumBlockX - 1;
    gridOut.originBlockY = minimumBlockY - 1;
    gridOut.gridWidthX = static_cast<std::uint32_t>(maximumBlockX - minimumBlockX + 3);
    gridOut.gridHeightY = static_cast<std::uint32_t>(maximumBlockY - minimumBlockY + 3);
    gridOut.nucleiOffset = totalNucleiInOut;
    totalNucleiInOut += static_cast<std::size_t>(gridOut.gridWidthX) * gridOut.gridHeightY;

    for (std::uint32_t index = 0U; index < sideCells; ++index) {
        const std::int64_t globalColumn = tileGlobalOriginColumn + static_cast<std::int64_t>(index);
        const std::int64_t blockColumn = floorDividePositive(globalColumn, blockCells);
        gridOut.columnCenterBlockLocalX[index] = static_cast<std::uint16_t>(blockColumn - gridOut.originBlockX);
        gridOut.columnCellWithinBlockX[index] = static_cast<float>(globalColumn - blockColumn * blockCells) + 0.5f;

        const std::int64_t globalRow = tileGlobalOriginRow + static_cast<std::int64_t>(index);
        const std::int64_t blockRow = floorDividePositive(globalRow, blockCells);
        gridOut.rowCenterBlockLocalY[index] = static_cast<std::uint16_t>(blockRow - gridOut.originBlockY);
        gridOut.rowCellWithinBlockY[index] = static_cast<float>(globalRow - blockRow * blockCells) + 0.5f;
    }
}

void populateFractureOctaveRowBand(const FractureOctaveGrid& grid, std::uint64_t octaveSeed, std::uint32_t beginBlockY,
                                   std::uint32_t endBlockY, CoolingPolygonNucleus* destination) noexcept {
    for (std::uint32_t localBlockY = beginBlockY; localBlockY < endBlockY; ++localBlockY) {
        const std::int64_t globalBlockY = grid.originBlockY + static_cast<std::int64_t>(localBlockY);
        const std::uint64_t rowKey = octaveSeed ^ (static_cast<std::uint64_t>(globalBlockY) * 0x94D049BB133111EBULL);
        CoolingPolygonNucleus* rowPointer = destination + static_cast<std::size_t>(localBlockY) * grid.gridWidthX;
        for (std::uint32_t localBlockX = 0U; localBlockX < grid.gridWidthX; ++localBlockX) {
            const std::int64_t globalBlockX = grid.originBlockX + static_cast<std::int64_t>(localBlockX);
            const std::uint64_t hash0 =
                advanceOutcropSplitMix64(rowKey ^ (static_cast<std::uint64_t>(globalBlockX) * 0x9E3779B97F4A7C15ULL));
            const std::uint64_t hash1 = advanceOutcropSplitMix64(hash0);
            const std::uint64_t hash2 = advanceOutcropSplitMix64(hash1);
            rowPointer[localBlockX] = CoolingPolygonNucleus{
                .offsetWithinBlockCellsX = (0.14f + 0.72f * outcropHashToUnitFloat(hash0)) * grid.blockCellsFloat,
                .offsetWithinBlockCellsY = (0.14f + 0.72f * outcropHashToUnitFloat(hash1)) * grid.blockCellsFloat,
                .slabStepOffset = 2.0f * outcropHashToUnitFloat(hash2) - 1.0f,
            };
        }
    }
}

inline void refreshCachedOctaveNeighborhood(const FractureOctaveGrid& octave, const CoolingPolygonNucleus* octaveNuclei,
                                            std::uint16_t centerBlockLocalX, std::uint32_t row,
                                            CachedOctaveNeighborhood& neighborhoodOut) noexcept {
    const float blockCellsFloat = octave.blockCellsFloat;
    const float cellWithinBlockY = octave.rowCellWithinBlockY[row];
    const std::size_t width = octave.gridWidthX;
    const CoolingPolygonNucleus* baseRow = octaveNuclei +
                                           static_cast<std::size_t>(octave.rowCenterBlockLocalY[row] - 1U) * width +
                                           (static_cast<std::size_t>(centerBlockLocalX) - 1U);
    const std::array<float, 3U> axisOffsets{-blockCellsFloat, 0.0f, blockCellsFloat};
    const std::array<float, 3U> shiftedCellY{cellWithinBlockY + blockCellsFloat, cellWithinBlockY,
                                             cellWithinBlockY - blockCellsFloat};
    for (std::size_t offsetY = 0U; offsetY < 3U; ++offsetY) {
        const float adjustedCellY = shiftedCellY[offsetY];
        const CoolingPolygonNucleus* rowPointer = baseRow + offsetY * width;
        const std::size_t slotBase = offsetY * 3U;
        for (std::size_t offsetX = 0U; offsetX < 3U; ++offsetX) {
            const auto& candidate = rowPointer[offsetX];
            const std::size_t slot = slotBase + offsetX;
            const float deltaY = adjustedCellY - candidate.offsetWithinBlockCellsY;
            neighborhoodOut.positionX[slot] = axisOffsets[offsetX] + candidate.offsetWithinBlockCellsX;
            neighborhoodOut.deltaY[slot] = deltaY;
            neighborhoodOut.deltaYSquared[slot] = deltaY * deltaY;
            neighborhoodOut.slabStepOffset[slot] = candidate.slabStepOffset;
        }
    }
}

[[nodiscard]] inline OctaveJointSample evaluateCachedOctaveNeighborhood(const CachedOctaveNeighborhood& neighborhood,
                                                                        float cellWithinBlockX, float cellSpacingMeters,
                                                                        float notchWidthMeters) noexcept {
    std::array<float, 9U> distancesSquared;
    for (std::size_t slot = 0U; slot < 9U; ++slot) {
        const float deltaX = cellWithinBlockX - neighborhood.positionX[slot];
        distancesSquared[slot] = deltaX * deltaX + neighborhood.deltaYSquared[slot];
    }

    float nearestDistanceSquared = distancesSquared[0U];
    float secondDistanceSquared = std::numeric_limits<float>::infinity();
    std::size_t nearestSlot = 0U;
    std::size_t secondSlot = 1U;
    for (std::size_t slot = 1U; slot < 9U; ++slot) {
        const float distanceSquared = distancesSquared[slot];
        if (distanceSquared < secondDistanceSquared) {
            if (distanceSquared < nearestDistanceSquared) {
                secondDistanceSquared = nearestDistanceSquared;
                secondSlot = nearestSlot;
                nearestDistanceSquared = distanceSquared;
                nearestSlot = slot;
            } else {
                secondDistanceSquared = distanceSquared;
                secondSlot = slot;
            }
        }
    }

    // Exact perpendicular distance to straight Voronoi cooling-joint bisector (Budkewitsch & Robin 1994).
    const float separationX = neighborhood.positionX[secondSlot] - neighborhood.positionX[nearestSlot];
    const float separationY = neighborhood.deltaY[nearestSlot] - neighborhood.deltaY[secondSlot];
    const float separationSquared = std::max(separationX * separationX + separationY * separationY, 1.0e-6f);
    const float halfGapMeters =
        0.5f * std::max(0.0f, secondDistanceSquared - nearestDistanceSquared) * cellSpacingMeters;
    if (halfGapMeters * halfGapMeters >= notchWidthMeters * notchWidthMeters * separationSquared) {
        return OctaveJointSample{.notchProfile = 0.0f, .slabStepOffset = neighborhood.slabStepOffset[nearestSlot]};
    }
    const float edgeDistanceMeters = halfGapMeters / std::sqrt(separationSquared);
    return OctaveJointSample{
        .notchProfile = 1.0f - smoothRampZeroOne(edgeDistanceMeters, 0.0f, notchWidthMeters),
        .slabStepOffset = neighborhood.slabStepOffset[nearestSlot],
    };
}

} // namespace

void applyStageCThermalContractionJointing(std::span<const float> cellSpacingMetersU,
                                           std::span<const float> cellSpacingMetersV, RegionalCrustTile& tileInOut,
                                           core::WorkQueue* workQueue) {
    if (tileInOut.isTriviallyFlat || tileInOut.intactElevationMeters.size() != totalCells ||
        tileInOut.granularThicknessMeters.size() != totalCells || tileInOut.elevationMeters.size() != totalCells ||
        tileInOut.rockDamage.size() != totalCells || tileInOut.caprockCompetence.size() != totalCells ||
        tileInOut.exhumationDepthMeters.size() != totalCells || cellSpacingMetersU.size() != totalCells ||
        cellSpacingMetersV.size() != totalCells) {
        return;
    }

    const auto& cornerRatios = tileInOut.cornerThermalContractionRatio;
    if (!(std::max({cornerRatios[0U], cornerRatios[1U], cornerRatios[2U], cornerRatios[3U]}) > 0.5f)) {
        return;
    }

    const std::int64_t tileGlobalOriginColumn =
        static_cast<std::int64_t>(tileInOut.key.tileX) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::int64_t tileGlobalOriginRow =
        static_cast<std::int64_t>(tileInOut.key.tileY) * static_cast<std::int64_t>(regionalTileCoreSideCells) -
        static_cast<std::int64_t>(regionalTileHaloCells);
    const std::uint64_t faceSeed = tileInOut.outcropRandomSeed ^
                                   (static_cast<std::uint64_t>(tileInOut.key.faceIndex + 1U) * 0xBF58476D1CE4E5B9ULL);

    // Reuse a per-thread contiguous nucleus buffer (~340 KiB) so large-block mmap/munmap TLB shootdowns never occur.
    thread_local std::vector<CoolingPolygonNucleus> threadScratchNuclei;
    std::array<FractureOctaveGrid, fractureOctaveCount> octaves;
    std::array<std::uint64_t, fractureOctaveCount> octaveSeeds;
    std::size_t totalNuclei = 0U;
    for (std::size_t octaveIndex = 0U; octaveIndex < fractureOctaveCount; ++octaveIndex) {
        prepareFractureOctaveLayout(tileGlobalOriginColumn, tileGlobalOriginRow,
                                    fractureOctaveConfigurations[octaveIndex].blockCells, totalNuclei,
                                    octaves[octaveIndex]);
        octaveSeeds[octaveIndex] =
            advanceOutcropSplitMix64(faceSeed ^ fractureOctaveConfigurations[octaveIndex].domainSalt);
    }
    if (threadScratchNuclei.size() < totalNuclei) {
        threadScratchNuclei.resize(totalNuclei);
    }
    CoolingPolygonNucleus* sharedNucleiBase = threadScratchNuclei.data();

    // Populate all three world-fixed Voronoi octave grids in 4 balanced parallel slices (3 Octave-0 bands + Octaves
    // 1-2).
    const std::uint32_t octave0Height = octaves[0U].gridHeightY;
    const std::uint32_t octave0Split1 = octave0Height / 3U;
    const std::uint32_t octave0Split2 = (2U * octave0Height) / 3U;
    const auto runPopulateSlice = [&](std::size_t sliceIndex) noexcept {
        if (sliceIndex == 0U) {
            populateFractureOctaveRowBand(octaves[0U], octaveSeeds[0U], 0U, octave0Split1,
                                          sharedNucleiBase + octaves[0U].nucleiOffset);
        } else if (sliceIndex == 1U) {
            populateFractureOctaveRowBand(octaves[0U], octaveSeeds[0U], octave0Split1, octave0Split2,
                                          sharedNucleiBase + octaves[0U].nucleiOffset);
        } else if (sliceIndex == 2U) {
            populateFractureOctaveRowBand(octaves[0U], octaveSeeds[0U], octave0Split2, octave0Height,
                                          sharedNucleiBase + octaves[0U].nucleiOffset);
        } else {
            populateFractureOctaveRowBand(octaves[1U], octaveSeeds[1U], 0U, octaves[1U].gridHeightY,
                                          sharedNucleiBase + octaves[1U].nucleiOffset);
            populateFractureOctaveRowBand(octaves[2U], octaveSeeds[2U], 0U, octaves[2U].gridHeightY,
                                          sharedNucleiBase + octaves[2U].nucleiOffset);
        }
    };
    if (workQueue != nullptr) {
        workQueue->runBatch(4U, runPopulateSlice);
    } else {
        for (std::size_t sliceIndex = 0U; sliceIndex < 4U; ++sliceIndex) {
            runPopulateSlice(sliceIndex);
        }
    }

    const bool hasFluidGrid = tileInOut.emplacedFluidThicknessMeters.size() == totalCells;
    const bool hasQuenchedGrid = tileInOut.quenchedCrustFraction.size() == totalCells;
    const auto& cornerCohesions = tileInOut.cornerRockCohesionPascals;
    const float referenceCohesionPascals = static_cast<float>(referenceIntactLaboratoryCohesionPascals);
    const bool hasCornerCohesion =
        std::max({cornerCohesions[0U], cornerCohesions[1U], cornerCohesions[2U], cornerCohesions[3U]}) > 0.0f;
    const float inverseLogLowBand =
        1.0f / approximateNaturalLogUnitBand(mediumJointSpacingMeters / minimumJointSpacingMeters);
    const float inverseLogHighBand =
        1.0f / approximateNaturalLogUnitBand(maximumJointSpacingMeters / mediumJointSpacingMeters);

    // 16 batches of 19 rows == 304 rows exactly (even 4-batch balance per worker on 4 threads).
    constexpr std::uint32_t rowsPerBatch = 19U;
    constexpr std::size_t batchCount = sideCells / rowsPerBatch;
    const auto processBatch = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);

        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const float coreFractionY = (static_cast<float>(row) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                                        static_cast<float>(regionalTileCoreSideCells);
            const float rowContractionLeft =
                (1.0f - coreFractionY) * cornerRatios[0U] + coreFractionY * cornerRatios[2U];
            const float rowContractionRight =
                (1.0f - coreFractionY) * cornerRatios[1U] + coreFractionY * cornerRatios[3U];
            const float rowCohesionLeft =
                (1.0f - coreFractionY) * cornerCohesions[0U] + coreFractionY * cornerCohesions[2U];
            const float rowCohesionRight =
                (1.0f - coreFractionY) * cornerCohesions[1U] + coreFractionY * cornerCohesions[3U];
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            std::array<std::uint16_t, fractureOctaveCount> cachedBlockX{0xFFFFU, 0xFFFFU, 0xFFFFU};
            std::array<CachedOctaveNeighborhood, fractureOctaveCount> cachedNeighborhoods;

            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t cellIndex = rowOffset + column;
                const float coreFractionX =
                    (static_cast<float>(column) - static_cast<float>(regionalTileHaloCells) + 0.5f) /
                    static_cast<float>(regionalTileCoreSideCells);
                const float localContraction =
                    std::max(0.0f, (1.0f - coreFractionX) * rowContractionLeft + coreFractionX * rowContractionRight);
                const float contractionActivity = smoothRampZeroOne(localContraction, 0.5f, 4.0f);
                if (!(contractionActivity > 1.0e-4f)) {
                    continue;
                }
                const float moltenSuppression =
                    hasFluidGrid
                        ? (1.0f - smoothRampZeroOne(tileInOut.emplacedFluidThicknessMeters[cellIndex], 0.02f, 0.20f))
                        : 1.0f;
                const float granularMeters = tileInOut.granularThicknessMeters[cellIndex];
                const float bedrockExposure = granularMeters > 0.0f ? std::exp(-granularMeters / 1.8f) : 1.0f;
                const float competence = std::clamp(tileInOut.caprockCompetence[cellIndex], 0.10f, 1.0f);
                const float fractureActivity =
                    contractionActivity * moltenSuppression * bedrockExposure * (0.45f + 0.55f * competence);
                if (!(fractureActivity > 1.0e-4f)) {
                    continue;
                }

                // Physical cooling-joint spacing L_phys in [4, 24] m (Goehring, Mahadevan & Morris 2009; Goehring &
                // Morris 2008; Budkewitsch & Robin 1994): cohesion & competence widen massive slabs while quenched
                // crusts, brittle damage, and stress-relieved thermal overstress tighten joint spacing.
                const float localCohesionPascals =
                    hasCornerCohesion
                        ? std::max(0.0f, (1.0f - coreFractionX) * rowCohesionLeft + coreFractionX * rowCohesionRight)
                        : referenceCohesionPascals;
                const float cohesionScale = std::clamp(localCohesionPascals / referenceCohesionPascals, 0.35f, 2.2f);
                const float contractionExcess = std::max(localContraction - 0.5f, 0.0f);
                const float overstressCompression =
                    1.0f / (1.0f + 0.32f * (contractionExcess / (1.0f + 0.95f * contractionExcess)));
                const float quenchedFraction =
                    hasQuenchedGrid ? std::clamp(tileInOut.quenchedCrustFraction[cellIndex], 0.0f, 1.0f) : 0.0f;
                const float damage = std::clamp(tileInOut.rockDamage[cellIndex], 0.0f, 1.0f);
                const float targetSpacingMeters =
                    std::clamp(14.5f * std::sqrt(cohesionScale) * (0.65f + 0.45f * competence) * overstressCompression *
                                   (1.0f - 0.52f * quenchedFraction) * (1.0f - 0.35f * damage),
                               minimumJointSpacingMeters, maximumJointSpacingMeters);
                const float notchWidthMeters = std::clamp(0.16f * targetSpacingMeters, 1.1f, 2.6f);
                const float spacingAmplitudeScale =
                    std::clamp(0.70f + 0.30f * (targetSpacingMeters / mediumJointSpacingMeters), 0.80f, 1.45f);

                std::array<std::size_t, 2U> activeOctaves{0U, 1U};
                float secondaryWeight = 0.0f;
                if (targetSpacingMeters <= mediumJointSpacingMeters) {
                    if (targetSpacingMeters > minimumJointSpacingMeters) {
                        secondaryWeight = smoothRampZeroOne(
                            approximateNaturalLogUnitBand(targetSpacingMeters / minimumJointSpacingMeters) *
                                inverseLogLowBand,
                            0.0f, 1.0f);
                    }
                } else {
                    activeOctaves = {1U, 2U};
                    secondaryWeight = targetSpacingMeters < maximumJointSpacingMeters
                                          ? smoothRampZeroOne(approximateNaturalLogUnitBand(targetSpacingMeters /
                                                                                            mediumJointSpacingMeters) *
                                                                  inverseLogHighBand,
                                                              0.0f, 1.0f)
                                          : 1.0f;
                }
                const std::array<float, 2U> activeWeights{1.0f - secondaryWeight, secondaryWeight};

                const float cellSpacingMeters = 0.5f * (cellSpacingMetersU[cellIndex] + cellSpacingMetersV[cellIndex]);
                float blendedNotchProfile = 0.0f;
                float blendedSlabOffset = 0.0f;
                for (std::size_t slot = 0U; slot < 2U; ++slot) {
                    const float weight = activeWeights[slot];
                    if (weight > 0.0f) {
                        const std::size_t octaveIndex = activeOctaves[slot];
                        const auto& octave = octaves[octaveIndex];
                        const std::uint16_t blockX = octave.columnCenterBlockLocalX[column];
                        if (blockX != cachedBlockX[octaveIndex]) {
                            refreshCachedOctaveNeighborhood(octave, sharedNucleiBase + octave.nucleiOffset, blockX, row,
                                                            cachedNeighborhoods[octaveIndex]);
                            cachedBlockX[octaveIndex] = blockX;
                        }
                        const auto sample = evaluateCachedOctaveNeighborhood(cachedNeighborhoods[octaveIndex],
                                                                             octave.columnCellWithinBlockX[column],
                                                                             cellSpacingMeters, notchWidthMeters);
                        blendedNotchProfile += weight * sample.notchProfile;
                        blendedSlabOffset += weight * (1.0f - sample.notchProfile) * sample.slabStepOffset;
                    }
                }

                const float crackIncisionMeters =
                    fractureActivity * spacingAmplitudeScale * (0.48f + 0.52f * damage) * blendedNotchProfile;
                const float spallRubbleMeters = 0.35f * crackIncisionMeters;
                const float slabStepMeters =
                    fractureActivity * spacingAmplitudeScale * (0.22f + 0.34f * damage) * blendedSlabOffset;

                tileInOut.intactElevationMeters[cellIndex] += slabStepMeters - crackIncisionMeters;
                tileInOut.granularThicknessMeters[cellIndex] += spallRubbleMeters;
                tileInOut.elevationMeters[cellIndex] += slabStepMeters - (crackIncisionMeters - spallRubbleMeters);
                tileInOut.exhumationDepthMeters[cellIndex] += crackIncisionMeters;
                tileInOut.rockDamage[cellIndex] =
                    std::clamp(damage + 0.28f * fractureActivity * blendedNotchProfile * (1.0f - damage), 0.0f, 1.0f);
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
