// Cohesive single-owner Stage C multi-scale Voronoi thermal-contraction jointing (624 lines): derives physical
// cooling-joint spacing in [4, 24] m from EOS cohesion, competence, quenched crust, damage, and stress-relieved
// overstress across three world-fixed incommensurately rotated hexagonal Voronoi octaves with exact 13-cell
// neighborhood completeness, physical exposure gating, and < 0.5 mm Stage C tile-boundary continuity.
#include "regional-crust-cascade/fn/ApplyStageCThermalContractionJointing.hpp"

#include "regional-crust-cascade/constant/RegionalCrustCascadeConstants.hpp"
#include "regional-crust-cascade/fn/EvaluateStageCOutcropMicroRelief.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::engine::regionalCrustCascade {
namespace {

constexpr std::uint32_t sideCells = regionalTileTotalSideCells;
constexpr std::size_t totalCells = regionalTileTotalCellCount;
constexpr std::size_t fractureOctaveCount = 3U;
constexpr std::size_t hexagonalStencilSize = 13U;
constexpr float minimumJointSpacingMeters = 4.0f;
constexpr float mediumJointSpacingMeters = 10.0f;
constexpr float maximumJointSpacingMeters = 24.0f;
constexpr double halfSquareRootThree = 0.86602540378443864676;
constexpr double twoOverSquareRootThree = 1.15470053837925152902;
// Scale factor 1 / sqrt(sqrt(3) / 2) keeps identical mean polygon area L^2 on the A_2 hexagonal lattice.
constexpr double hexagonalAreaEquivalenceScale = 1.0745699318235420;

struct FractureOctaveConfiguration {
    double targetCells = 2.0;
    double rotationCosine = 1.0;
    double rotationSine = 0.0;
    std::uint64_t domainSalt = 0U;
};

// Three world-fixed incommensurately rotated hexagonal Voronoi octaves (23 deg @ ~4 m quenched, 61 deg @ ~10 m medium,
// 109 deg @ ~24 m massive bedrock) eliminating orthogonal square-grid waffle rows while preserving exact tile seams.
constexpr std::array<FractureOctaveConfiguration, fractureOctaveCount> fractureOctaveConfigurations{{
    {.targetCells = 2.0,
     .rotationCosine = 0.9205048534524403,
     .rotationSine = 0.3907311284892737,
     .domainSalt = 0xD1B54A32D192ED03ULL},
    {.targetCells = 5.0,
     .rotationCosine = 0.4848096202463370,
     .rotationSine = 0.8746197071393957,
     .domainSalt = 0xA24BAED4963EE407ULL},
    {.targetCells = 12.0,
     .rotationCosine = -0.3255681544571567,
     .rotationSine = 0.9455185755993168,
     .domainSalt = 0x6C62272E07BB0142ULL},
}};

// Complete 13-cell hexagonal neighborhood (center + 6 ring-1 @ 1.0 + 6 close ring-2 @ sqrt(3)): with isotropic nucleus
// jitter <= 0.40 * step, both nearest and second-nearest Voronoi nuclei are mathematically guaranteed inside the set.
constexpr std::array<std::pair<std::int64_t, std::int64_t>, hexagonalStencilSize> hexagonalStencilOffsets{{
    {0, 0},
    {1, 0},
    {-1, 0},
    {0, 1},
    {0, -1},
    {1, -1},
    {-1, 1},
    {1, 1},
    {-1, -1},
    {2, -1},
    {-2, 1},
    {1, -2},
    {-1, 2},
}};

struct CoolingPolygonNucleus {
    float localRotatedX;
    float localRotatedY;
    float slabStepOffset;
};

struct FractureOctaveGrid {
    double latticeStepCells = 2.0;
    double inverseLatticeStepCells = 0.5;
    double rotationCosine = 1.0;
    double rotationSine = 0.0;
    double originRotatedX = 0.0;
    double originRotatedY = 0.0;
    std::int64_t originAxialU = 0;
    std::int64_t originAxialV = 0;
    std::uint32_t gridWidthU = 0U;
    std::uint32_t gridHeightV = 0U;
    std::size_t nucleiOffset = 0U;
};

struct CachedHexagonalNeighborhood {
    std::array<float, hexagonalStencilSize> positionX;
    std::array<float, hexagonalStencilSize> positionY;
    std::array<float, hexagonalStencilSize> slabStepOffset;
};

struct OctaveJointSample {
    float notchProfile = 0.0f;
    float slabStepOffset = 0.0f;
};

// Inline 5-term artanh series for ln(ratio) on ratio in [1.0, 2.5] (< 1.2e-5 error, exact 0 at 1.0, zero libm calls).
[[nodiscard]] inline float approximateNaturalLogUnitBand(float ratio) noexcept {
    const float artanhArgument = (ratio - 1.0f) / (ratio + 1.0f);
    const float squared = artanhArgument * artanhArgument;
    const float series =
        1.0f + squared * ((1.0f / 3.0f) + squared * ((1.0f / 5.0f) + squared * ((1.0f / 7.0f) + squared / 9.0f)));
    return 2.0f * artanhArgument * series;
}

inline void computeNearestHexagonalAxialCell(double rotatedX, double rotatedY, double inverseLatticeStepCells,
                                             std::int64_t& axialUOut, std::int64_t& axialVOut) noexcept {
    const double scaledP = rotatedX * inverseLatticeStepCells;
    const double scaledQ = rotatedY * inverseLatticeStepCells;
    const double fractionalV = twoOverSquareRootThree * scaledQ;
    const double fractionalU = scaledP - 0.5 * fractionalV;
    const double fractionalW = -fractionalU - fractionalV;
    std::int64_t roundedU = static_cast<std::int64_t>(std::floor(fractionalU + 0.5));
    std::int64_t roundedV = static_cast<std::int64_t>(std::floor(fractionalV + 0.5));
    const std::int64_t roundedW = static_cast<std::int64_t>(std::floor(fractionalW + 0.5));
    const double errorU = std::abs(static_cast<double>(roundedU) - fractionalU);
    const double errorV = std::abs(static_cast<double>(roundedV) - fractionalV);
    const double errorW = std::abs(static_cast<double>(roundedW) - fractionalW);
    if (errorU > errorV && errorU > errorW) {
        roundedU = -roundedV - roundedW;
    } else if (errorV > errorW) {
        roundedV = -roundedU - roundedW;
    }
    axialUOut = roundedU;
    axialVOut = roundedV;
}

void prepareFractureOctaveLayout(std::int64_t tileGlobalOriginColumn, std::int64_t tileGlobalOriginRow,
                                 const FractureOctaveConfiguration& configuration, std::size_t& totalNucleiInOut,
                                 FractureOctaveGrid& gridOut) noexcept {
    gridOut.latticeStepCells = configuration.targetCells * hexagonalAreaEquivalenceScale;
    gridOut.inverseLatticeStepCells = 1.0 / gridOut.latticeStepCells;
    gridOut.rotationCosine = configuration.rotationCosine;
    gridOut.rotationSine = configuration.rotationSine;

    const double originX = static_cast<double>(tileGlobalOriginColumn) + 0.5;
    const double originY = static_cast<double>(tileGlobalOriginRow) + 0.5;
    gridOut.originRotatedX = originX * configuration.rotationCosine - originY * configuration.rotationSine;
    gridOut.originRotatedY = originX * configuration.rotationSine + originY * configuration.rotationCosine;

    const double maximumSpan = static_cast<double>(sideCells - 1U);
    const std::array<std::pair<double, double>, 4U> corners{{
        {originX, originY},
        {originX + maximumSpan, originY},
        {originX, originY + maximumSpan},
        {originX + maximumSpan, originY + maximumSpan},
    }};
    std::int64_t minimumAxialU = std::numeric_limits<std::int64_t>::max();
    std::int64_t maximumAxialU = std::numeric_limits<std::int64_t>::min();
    std::int64_t minimumAxialV = std::numeric_limits<std::int64_t>::max();
    std::int64_t maximumAxialV = std::numeric_limits<std::int64_t>::min();
    for (const auto& [cornerX, cornerY] : corners) {
        const double rotatedX = cornerX * configuration.rotationCosine - cornerY * configuration.rotationSine;
        const double rotatedY = cornerX * configuration.rotationSine + cornerY * configuration.rotationCosine;
        std::int64_t axialU = 0;
        std::int64_t axialV = 0;
        computeNearestHexagonalAxialCell(rotatedX, rotatedY, gridOut.inverseLatticeStepCells, axialU, axialV);
        minimumAxialU = std::min(minimumAxialU, axialU);
        maximumAxialU = std::max(maximumAxialU, axialU);
        minimumAxialV = std::min(minimumAxialV, axialV);
        maximumAxialV = std::max(maximumAxialV, axialV);
    }

    constexpr std::int64_t stencilMargin = 3;
    gridOut.originAxialU = minimumAxialU - stencilMargin;
    gridOut.originAxialV = minimumAxialV - stencilMargin;
    gridOut.gridWidthU = static_cast<std::uint32_t>((maximumAxialU - minimumAxialU) + 2 * stencilMargin + 1);
    gridOut.gridHeightV = static_cast<std::uint32_t>((maximumAxialV - minimumAxialV) + 2 * stencilMargin + 1);
    gridOut.nucleiOffset = totalNucleiInOut;
    totalNucleiInOut += static_cast<std::size_t>(gridOut.gridWidthU) * gridOut.gridHeightV;
}

void populateFractureOctaveRowBand(const FractureOctaveGrid& grid, std::uint64_t octaveSeed, std::uint32_t beginLocalV,
                                   std::uint32_t endLocalV, CoolingPolygonNucleus* destination) noexcept {
    const double stepCells = grid.latticeStepCells;
    const float maximumJitterRadius = static_cast<float>(0.40 * stepCells);
    for (std::uint32_t localV = beginLocalV; localV < endLocalV; ++localV) {
        const std::int64_t globalAxialV = grid.originAxialV + static_cast<std::int64_t>(localV);
        const std::uint64_t rowKey = octaveSeed ^ (static_cast<std::uint64_t>(globalAxialV) * 0x94D049BB133111EBULL);
        const double centerQ = stepCells * halfSquareRootThree * static_cast<double>(globalAxialV);
        const double halfAxialVShift = 0.5 * static_cast<double>(globalAxialV);
        CoolingPolygonNucleus* rowPointer = destination + static_cast<std::size_t>(localV) * grid.gridWidthU;
        for (std::uint32_t localU = 0U; localU < grid.gridWidthU; ++localU) {
            const std::int64_t globalAxialU = grid.originAxialU + static_cast<std::int64_t>(localU);
            const std::uint64_t hash0 =
                advanceOutcropSplitMix64(rowKey ^ (static_cast<std::uint64_t>(globalAxialU) * 0x9E3779B97F4A7C15ULL));
            const std::uint64_t hash1 = advanceOutcropSplitMix64(hash0);
            const std::uint64_t hash2 = advanceOutcropSplitMix64(hash1);

            // Isotropic disk jitter <= 0.40 * stepCells (zero trig calls -> deterministic across platforms & no axes).
            const float rawJitterX = 2.0f * outcropHashToUnitFloat(hash0) - 1.0f;
            const float rawJitterY = 2.0f * outcropHashToUnitFloat(hash1) - 1.0f;
            const float squareRadius = std::max(std::abs(rawJitterX), std::abs(rawJitterY));
            const float euclideanLengthSquared = rawJitterX * rawJitterX + rawJitterY * rawJitterY;
            const float diskScale = euclideanLengthSquared > 1.0e-12f
                                        ? (maximumJitterRadius * squareRadius / std::sqrt(euclideanLengthSquared))
                                        : 0.0f;
            const double centerP = stepCells * (static_cast<double>(globalAxialU) + halfAxialVShift);
            rowPointer[localU] = CoolingPolygonNucleus{
                .localRotatedX =
                    static_cast<float>((centerP + static_cast<double>(rawJitterX * diskScale)) - grid.originRotatedX),
                .localRotatedY =
                    static_cast<float>((centerQ + static_cast<double>(rawJitterY * diskScale)) - grid.originRotatedY),
                .slabStepOffset = 2.0f * outcropHashToUnitFloat(hash2) - 1.0f,
            };
        }
    }
}

inline void refreshCachedHexagonalNeighborhood(const FractureOctaveGrid& octave,
                                               const CoolingPolygonNucleus* octaveNuclei, std::int64_t centerAxialU,
                                               std::int64_t centerAxialV,
                                               CachedHexagonalNeighborhood& neighborhoodOut) noexcept {
    const std::int64_t baseLocalU = centerAxialU - octave.originAxialU;
    const std::int64_t baseLocalV = centerAxialV - octave.originAxialV;
    const std::size_t widthU = octave.gridWidthU;
    for (std::size_t slot = 0U; slot < hexagonalStencilSize; ++slot) {
        const std::size_t localU = static_cast<std::size_t>(baseLocalU + hexagonalStencilOffsets[slot].first);
        const std::size_t localV = static_cast<std::size_t>(baseLocalV + hexagonalStencilOffsets[slot].second);
        const auto& nucleus = octaveNuclei[localV * widthU + localU];
        neighborhoodOut.positionX[slot] = nucleus.localRotatedX;
        neighborhoodOut.positionY[slot] = nucleus.localRotatedY;
        neighborhoodOut.slabStepOffset[slot] = nucleus.slabStepOffset;
    }
}

[[nodiscard]] inline OctaveJointSample evaluateCachedHexagonalNeighborhood(
    const CachedHexagonalNeighborhood& neighborhood, float queryRotatedX, float queryRotatedY, float cellSpacingMeters,
    float notchWidthMeters) noexcept {
    float nearestDistanceSquared = std::numeric_limits<float>::infinity();
    float secondDistanceSquared = std::numeric_limits<float>::infinity();
    std::size_t nearestSlot = 0U;
    std::size_t secondSlot = 1U;
    for (std::size_t slot = 0U; slot < hexagonalStencilSize; ++slot) {
        const float deltaX = queryRotatedX - neighborhood.positionX[slot];
        const float deltaY = queryRotatedY - neighborhood.positionY[slot];
        const float distanceSquared = deltaX * deltaX + deltaY * deltaY;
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
    const float separationY = neighborhood.positionY[secondSlot] - neighborhood.positionY[nearestSlot];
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

    // Reuse a per-thread contiguous nucleus buffer so large-block mmap/munmap TLB shootdowns never occur.
    thread_local std::vector<CoolingPolygonNucleus> threadScratchNuclei;
    std::array<FractureOctaveGrid, fractureOctaveCount> octaves;
    std::array<std::uint64_t, fractureOctaveCount> octaveSeeds;
    std::size_t totalNuclei = 0U;
    for (std::size_t octaveIndex = 0U; octaveIndex < fractureOctaveCount; ++octaveIndex) {
        prepareFractureOctaveLayout(tileGlobalOriginColumn, tileGlobalOriginRow,
                                    fractureOctaveConfigurations[octaveIndex], totalNuclei, octaves[octaveIndex]);
        octaveSeeds[octaveIndex] =
            advanceOutcropSplitMix64(faceSeed ^ fractureOctaveConfigurations[octaveIndex].domainSalt);
    }
    if (threadScratchNuclei.size() < totalNuclei) {
        threadScratchNuclei.resize(totalNuclei);
    }
    CoolingPolygonNucleus* sharedNucleiBase = threadScratchNuclei.data();

    // Populate all three world-fixed rotated hexagonal octave grids in 4 balanced parallel slices.
    const std::uint32_t octave0Height = octaves[0U].gridHeightV;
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
            populateFractureOctaveRowBand(octaves[1U], octaveSeeds[1U], 0U, octaves[1U].gridHeightV,
                                          sharedNucleiBase + octaves[1U].nucleiOffset);
            populateFractureOctaveRowBand(octaves[2U], octaveSeeds[2U], 0U, octaves[2U].gridHeightV,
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

    // Read-only elevation snapshot guarantees race-free, bitwise-deterministic 1T == 4T local slope evaluation.
    const std::vector<float> initialElevationMeters = tileInOut.elevationMeters;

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
    std::vector<float> displacedSpallVolumeCubicMeters(totalCells, 0.0f);
    std::vector<float> crackNotchProfileGrid(totalCells, 0.0f);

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
            const std::uint32_t rowNorth = row > 0U ? (row - 1U) : 0U;
            const std::uint32_t rowSouth = row + 1U < sideCells ? (row + 1U) : (sideCells - 1U);
            const double rowFloat = static_cast<double>(row);

            std::array<std::int64_t, fractureOctaveCount> cachedAxialU{std::numeric_limits<std::int64_t>::min(),
                                                                       std::numeric_limits<std::int64_t>::min(),
                                                                       std::numeric_limits<std::int64_t>::min()};
            std::array<std::int64_t, fractureOctaveCount> cachedAxialV{std::numeric_limits<std::int64_t>::min(),
                                                                       std::numeric_limits<std::int64_t>::min(),
                                                                       std::numeric_limits<std::int64_t>::min()};
            std::array<CachedHexagonalNeighborhood, fractureOctaveCount> cachedNeighborhoods;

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
                        ? (1.0f - smoothRampZeroOne(tileInOut.emplacedFluidThicknessMeters[cellIndex], 0.005f, 0.08f))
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
                const float notchWidthMeters = std::clamp(0.11f * targetSpacingMeters, 0.75f, 1.8f);
                const float spacingAmplitudeScale =
                    std::clamp(0.70f + 0.30f * (targetSpacingMeters / mediumJointSpacingMeters), 0.80f, 1.45f);

                // Gate bold raised slab steps & deep polygonal joints to quenched crusts, damaged fault zones, and
                // steep exposed outcrops so flat undamaged plains remain clean instead of forming a uniform waffle pan.
                const std::uint32_t columnWest = column > 0U ? (column - 1U) : 0U;
                const std::uint32_t columnEast = column + 1U < sideCells ? (column + 1U) : (sideCells - 1U);
                const float spacingU = std::max(cellSpacingMetersU[cellIndex], 0.5f);
                const float spacingV = std::max(cellSpacingMetersV[cellIndex], 0.5f);
                const float slopeU =
                    (initialElevationMeters[rowOffset + columnEast] - initialElevationMeters[rowOffset + columnWest]) /
                    (static_cast<float>(columnEast - columnWest) * spacingU);
                const float slopeV = (initialElevationMeters[static_cast<std::size_t>(rowSouth) * sideCells + column] -
                                      initialElevationMeters[static_cast<std::size_t>(rowNorth) * sideCells + column]) /
                                     (static_cast<float>(rowSouth - rowNorth) * spacingV);
                const float localSlopeSquared = slopeU * slopeU + slopeV * slopeV;
                const float localSlopeExposure =
                    localSlopeSquared > 0.0144f ? smoothRampZeroOne(std::sqrt(localSlopeSquared), 0.12f, 0.40f) : 0.0f;
                const float exposureSignal = std::max({quenchedFraction, damage, localSlopeExposure});
                const float crackExposureScale = 0.30f + 0.70f * exposureSignal;
                const float slabExposureScale = 0.15f + 0.85f * exposureSignal;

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

                const float cellSpacingMeters = 0.5f * (spacingU + spacingV);
                const double columnFloat = static_cast<double>(column);
                float blendedNotchProfile = 0.0f;
                float blendedSlabOffset = 0.0f;
                for (std::size_t slot = 0U; slot < 2U; ++slot) {
                    const float weight = activeWeights[slot];
                    if (weight > 0.0f) {
                        const std::size_t octaveIndex = activeOctaves[slot];
                        const auto& octave = octaves[octaveIndex];
                        const double localRotatedX =
                            columnFloat * octave.rotationCosine - rowFloat * octave.rotationSine;
                        const double localRotatedY =
                            columnFloat * octave.rotationSine + rowFloat * octave.rotationCosine;
                        std::int64_t axialU = 0;
                        std::int64_t axialV = 0;
                        computeNearestHexagonalAxialCell(octave.originRotatedX + localRotatedX,
                                                         octave.originRotatedY + localRotatedY,
                                                         octave.inverseLatticeStepCells, axialU, axialV);
                        if (axialU != cachedAxialU[octaveIndex] || axialV != cachedAxialV[octaveIndex]) {
                            refreshCachedHexagonalNeighborhood(octave, sharedNucleiBase + octave.nucleiOffset, axialU,
                                                               axialV, cachedNeighborhoods[octaveIndex]);
                            cachedAxialU[octaveIndex] = axialU;
                            cachedAxialV[octaveIndex] = axialV;
                        }
                        const auto sample = evaluateCachedHexagonalNeighborhood(
                            cachedNeighborhoods[octaveIndex], static_cast<float>(localRotatedX),
                            static_cast<float>(localRotatedY), cellSpacingMeters, notchWidthMeters);
                        blendedNotchProfile += weight * sample.notchProfile;
                        blendedSlabOffset += weight * (1.0f - sample.notchProfile) * sample.slabStepOffset;
                    }
                }

                const float crackIncisionMeters = fractureActivity * spacingAmplitudeScale * crackExposureScale *
                                                  (0.48f + 0.52f * damage) * blendedNotchProfile;
                const float inPlaceRubbleMeters = 0.35f * crackIncisionMeters;
                const float displacedSpallMeters = crackIncisionMeters - inPlaceRubbleMeters;
                const float slabStepMeters = fractureActivity * spacingAmplitudeScale * slabExposureScale *
                                             (0.22f + 0.34f * damage) * blendedSlabOffset;

                tileInOut.intactElevationMeters[cellIndex] += slabStepMeters - crackIncisionMeters;
                tileInOut.granularThicknessMeters[cellIndex] += inPlaceRubbleMeters;
                tileInOut.elevationMeters[cellIndex] += slabStepMeters - displacedSpallMeters;
                tileInOut.exhumationDepthMeters[cellIndex] += crackIncisionMeters;
                tileInOut.rockDamage[cellIndex] = std::clamp(damage + 0.28f * fractureActivity * crackExposureScale *
                                                                          blendedNotchProfile * (1.0f - damage),
                                                             0.0f, 1.0f);
                const float cellArea = std::max(spacingU * spacingV, 1.0f);
                displacedSpallVolumeCubicMeters[cellIndex] = displacedSpallMeters * cellArea;
                crackNotchProfileGrid[cellIndex] = blendedNotchProfile;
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

    // Pass 2 (stencil radius 1, strictly deterministic across thread counts): redistribute 100% of displaced crack
    // rock volume conservatively as granular spall onto immediately adjacent polygon rims/shoulders (0% mass loss).
    std::vector<float> donorNeighborWeightSums(totalCells, 0.0f);
    const auto computeDonorWeights = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                if (!(displacedSpallVolumeCubicMeters[center] > 0.0f)) {
                    continue;
                }
                float weightSum = 0.0f;
                if (column > 0U) {
                    weightSum += std::max(0.05f, 1.0f - crackNotchProfileGrid[center - 1U]);
                }
                if (column + 1U < sideCells) {
                    weightSum += std::max(0.05f, 1.0f - crackNotchProfileGrid[center + 1U]);
                }
                if (row > 0U) {
                    weightSum += std::max(0.05f, 1.0f - crackNotchProfileGrid[center - sideCells]);
                }
                if (row + 1U < sideCells) {
                    weightSum += std::max(0.05f, 1.0f - crackNotchProfileGrid[center + sideCells]);
                }
                donorNeighborWeightSums[center] = weightSum;
            }
        }
    };
    const auto gatherRedistributedSpall = [&](std::size_t batchIndex) noexcept {
        const std::uint32_t beginRow = static_cast<std::uint32_t>(batchIndex * rowsPerBatch);
        const std::uint32_t endRow = std::min(beginRow + rowsPerBatch, sideCells);
        for (std::uint32_t row = beginRow; row < endRow; ++row) {
            const std::size_t rowOffset = static_cast<std::size_t>(row) * sideCells;
            for (std::uint32_t column = 0U; column < sideCells; ++column) {
                const std::size_t center = rowOffset + column;
                const float receiverWeight = std::max(0.05f, 1.0f - crackNotchProfileGrid[center]);
                float receivedVolumeCubicMeters = 0.0f;
                const auto gatherFromNeighbor = [&](std::size_t neighbor) noexcept {
                    const float donorVolume = displacedSpallVolumeCubicMeters[neighbor];
                    const float donorWeightSum = donorNeighborWeightSums[neighbor];
                    if (donorVolume > 0.0f && donorWeightSum > 0.0f) {
                        receivedVolumeCubicMeters += donorVolume * (receiverWeight / donorWeightSum);
                    }
                };
                if (column > 0U) {
                    gatherFromNeighbor(center - 1U);
                }
                if (column + 1U < sideCells) {
                    gatherFromNeighbor(center + 1U);
                }
                if (row > 0U) {
                    gatherFromNeighbor(center - sideCells);
                }
                if (row + 1U < sideCells) {
                    gatherFromNeighbor(center + sideCells);
                }
                if (receivedVolumeCubicMeters > 0.0f) {
                    const float cellArea = std::max(cellSpacingMetersU[center] * cellSpacingMetersV[center], 1.0f);
                    const float receivedMeters = receivedVolumeCubicMeters / cellArea;
                    tileInOut.granularThicknessMeters[center] += receivedMeters;
                    const float fluidMeters =
                        (tileInOut.hasMobileFluid && tileInOut.emplacedFluidThicknessMeters.size() == totalCells)
                            ? std::max(tileInOut.emplacedFluidThicknessMeters[center], 0.0f)
                            : 0.0f;
                    tileInOut.elevationMeters[center] = tileInOut.intactElevationMeters[center] +
                                                        tileInOut.granularThicknessMeters[center] + fluidMeters;
                }
            }
        }
    };
    if (workQueue != nullptr && batchCount > 1U) {
        workQueue->runBatch(batchCount, computeDonorWeights);
        workQueue->runBatch(batchCount, gatherRedistributedSpall);
    } else {
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            computeDonorWeights(batchIndex);
        }
        for (std::size_t batchIndex = 0U; batchIndex < batchCount; ++batchIndex) {
            gatherRedistributedSpall(batchIndex);
        }
    }
}

} // namespace derivean::engine::regionalCrustCascade
