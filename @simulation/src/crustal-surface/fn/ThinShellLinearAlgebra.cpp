// Cohesive thin-shell plate linear algebra, fused PCG kernels, and skin aggregation (382 lines): fixed-chunk
// reductions and portable Google Highway SIMD kernels guarantee 1T == NT bitwise determinism (docs/credits.md).
#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "crustal-surface/fn/StratigraphyMultiSpeciesInventory.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <numeric>

namespace derivean::simulation::crustalSurface {
namespace {

constexpr std::size_t innerProductBlockSize = 4096U;
constexpr std::uint32_t tangentBlockRowChunkSize = 1024U;

template <typename Callback>
void dispatchLinearAlgebraChunks(std::size_t chunkCount, core::WorkQueue* workQueue, Callback&& callback) {
    if (workQueue != nullptr && chunkCount >= 2U) {
        workQueue->runBatch(chunkCount, callback);
    } else {
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            callback(chunkIndex);
        }
    }
}

[[nodiscard]] double combineBlockSumsDeterministically(std::span<const double> blockSums) noexcept {
    world::CompensatedSum totalSum{};
    for (const double blockSum : blockSums) {
        world::accumulate(totalSum, blockSum);
    }
    return world::combined(totalSum);
}

void evaluateTangentBlockRowProduct(std::uint32_t cellIndex, const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                    const double* vectorData, double& productEastOut,
                                    double& productNorthOut) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::FixedTag<double, 2> doublePairTag;
    const auto selfVector = highway::LoadU(doublePairTag, vectorData + static_cast<std::size_t>(cellIndex) * 2U);
    const auto& diagonal = matrix.diagonalBlocks[cellIndex];
    auto accumulatorRow0 = highway::Mul(highway::LoadU(doublePairTag, diagonal.data()), selfVector);
    auto accumulatorRow1 = highway::Mul(highway::LoadU(doublePairTag, diagonal.data() + 2U), selfVector);
    const std::size_t rowBegin = matrix.rowOffsets[cellIndex];
    const std::size_t rowEnd = matrix.rowOffsets[static_cast<std::size_t>(cellIndex) + 1U];
    const auto* neighborCells = matrix.neighborCells.data();
    const auto* offDiagonals = matrix.offDiagonalBlocks.data();
    for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
        const auto neighborVector =
            highway::LoadU(doublePairTag, vectorData + static_cast<std::size_t>(neighborCells[slot]) * 2U);
        const auto& offDiagonal = offDiagonals[slot];
        accumulatorRow0 =
            highway::MulAdd(highway::LoadU(doublePairTag, offDiagonal.data()), neighborVector, accumulatorRow0);
        accumulatorRow1 =
            highway::MulAdd(highway::LoadU(doublePairTag, offDiagonal.data() + 2U), neighborVector, accumulatorRow1);
    }
    productEastOut = highway::ReduceSum(doublePairTag, accumulatorRow0);
    productNorthOut = highway::ReduceSum(doublePairTag, accumulatorRow1);
}

} // namespace

double computeDeterministicInnerProduct(std::span<const double> leftVector, std::span<const double> rightVector,
                                        std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::size_t count = leftVector.size();
    const std::size_t blockCount = (count + innerProductBlockSize - 1U) / innerProductBlockSize;
    blockSumsScratch.resize(blockCount);

    const double* leftData = leftVector.data();
    const double* rightData = rightVector.data();
    dispatchLinearAlgebraChunks(blockCount, workQueue, [&](std::size_t blockIndex) noexcept {
        namespace highway = hwy::HWY_NAMESPACE;
        const highway::ScalableTag<double> doubleTag;
        const std::size_t laneCount = highway::Lanes(doubleTag);
        const std::size_t beginIndex = blockIndex * innerProductBlockSize;
        const std::size_t endIndex = std::min(beginIndex + innerProductBlockSize, count);
        auto vectorSum = highway::Zero(doubleTag);
        std::size_t index = beginIndex;
        for (; index + laneCount <= endIndex; index += laneCount) {
            vectorSum = highway::MulAdd(highway::LoadU(doubleTag, leftData + index),
                                        highway::LoadU(doubleTag, rightData + index), vectorSum);
        }
        double localSum = highway::ReduceSum(doubleTag, vectorSum);
        for (; index < endIndex; ++index) {
            localSum += leftData[index] * rightData[index];
        }
        blockSumsScratch[blockIndex] = localSum;
    });
    return combineBlockSumsDeterministically(blockSumsScratch);
}

double multiplyTangentBlockOperatorAndInnerProduct(const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                                   std::span<const double> inputVector, std::span<double> outputVector,
                                                   std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    const std::size_t chunkCount =
        (static_cast<std::size_t>(cellCount) + tangentBlockRowChunkSize - 1U) / tangentBlockRowChunkSize;
    blockSumsScratch.resize(chunkCount);

    const double* inputData = inputVector.data();
    double* outputData = outputVector.data();
    dispatchLinearAlgebraChunks(chunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * tangentBlockRowChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + tangentBlockRowChunkSize, cellCount));
        double localDot = 0.0;
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double accumulatorEast = 0.0;
            double accumulatorNorth = 0.0;
            evaluateTangentBlockRowProduct(cellIndex, matrix, inputData, accumulatorEast, accumulatorNorth);
            outputData[2U * cellIndex] = accumulatorEast;
            outputData[2U * cellIndex + 1U] = accumulatorNorth;
            localDot += inputData[2U * cellIndex] * accumulatorEast + inputData[2U * cellIndex + 1U] * accumulatorNorth;
        }
        blockSumsScratch[chunkIndex] = localDot;
    });
    return combineBlockSumsDeterministically(blockSumsScratch);
}

double computeTangentBlockResidualAndNormSquared(const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                                 std::span<const double> velocityVector,
                                                 std::span<const double> rightHandSideVector,
                                                 std::span<double> residualVectorOut,
                                                 std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    const std::size_t chunkCount =
        (static_cast<std::size_t>(cellCount) + tangentBlockRowChunkSize - 1U) / tangentBlockRowChunkSize;
    blockSumsScratch.resize(chunkCount);

    const double* velocityData = velocityVector.data();
    const double* rightHandSideData = rightHandSideVector.data();
    double* residualData = residualVectorOut.data();
    dispatchLinearAlgebraChunks(chunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * tangentBlockRowChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + tangentBlockRowChunkSize, cellCount));
        double localNormSquared = 0.0;
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            double accumulatorEast = 0.0;
            double accumulatorNorth = 0.0;
            evaluateTangentBlockRowProduct(cellIndex, matrix, velocityData, accumulatorEast, accumulatorNorth);
            const double residualEast = rightHandSideData[2U * cellIndex] - accumulatorEast;
            const double residualNorth = rightHandSideData[2U * cellIndex + 1U] - accumulatorNorth;
            residualData[2U * cellIndex] = residualEast;
            residualData[2U * cellIndex + 1U] = residualNorth;
            localNormSquared += residualEast * residualEast + residualNorth * residualNorth;
        }
        blockSumsScratch[chunkIndex] = localNormSquared;
    });
    return combineBlockSumsDeterministically(blockSumsScratch);
}

void relaxPlateVelocityAndComputeNorms(std::span<const double> previousVelocity, std::span<double> velocityInOut,
                                       std::vector<double>& blockSumsScratch, double& deltaSquaredOut,
                                       double& velocitySquaredOut, core::WorkQueue* workQueue) {
    const std::size_t count = velocityInOut.size();
    const std::size_t blockCount = (count + innerProductBlockSize - 1U) / innerProductBlockSize;
    blockSumsScratch.resize(blockCount * 2U);

    const double* previousData = previousVelocity.data();
    double* velocityData = velocityInOut.data();
    dispatchLinearAlgebraChunks(blockCount, workQueue, [&](std::size_t blockIndex) noexcept {
        namespace highway = hwy::HWY_NAMESPACE;
        const highway::ScalableTag<double> doubleTag;
        const std::size_t laneCount = highway::Lanes(doubleTag);
        const auto weightCurrent = highway::Set(doubleTag, 0.75);
        const auto weightPrevious = highway::Set(doubleTag, 0.25);
        const std::size_t beginIndex = blockIndex * innerProductBlockSize;
        const std::size_t endIndex = std::min(beginIndex + innerProductBlockSize, count);
        auto vectorDeltaSquared = highway::Zero(doubleTag);
        auto vectorVelocitySquared = highway::Zero(doubleTag);
        std::size_t index = beginIndex;
        for (; index + laneCount <= endIndex; index += laneCount) {
            const auto previous = highway::LoadU(doubleTag, previousData + index);
            const auto current = highway::LoadU(doubleTag, velocityData + index);
            const auto relaxed = highway::MulAdd(weightCurrent, current, highway::Mul(weightPrevious, previous));
            const auto delta = highway::Sub(relaxed, previous);
            highway::StoreU(relaxed, doubleTag, velocityData + index);
            vectorDeltaSquared = highway::MulAdd(delta, delta, vectorDeltaSquared);
            vectorVelocitySquared = highway::MulAdd(relaxed, relaxed, vectorVelocitySquared);
        }
        double localDeltaSquared = highway::ReduceSum(doubleTag, vectorDeltaSquared);
        double localVelocitySquared = highway::ReduceSum(doubleTag, vectorVelocitySquared);
        for (; index < endIndex; ++index) {
            const double previous = previousData[index];
            const double relaxed = 0.75 * velocityData[index] + 0.25 * previous;
            const double delta = relaxed - previous;
            velocityData[index] = relaxed;
            localDeltaSquared += delta * delta;
            localVelocitySquared += relaxed * relaxed;
        }
        blockSumsScratch[blockIndex] = localDeltaSquared;
        blockSumsScratch[blockCount + blockIndex] = localVelocitySquared;
    });

    deltaSquaredOut = combineBlockSumsDeterministically(std::span<const double>(blockSumsScratch.data(), blockCount));
    velocitySquaredOut =
        combineBlockSumsDeterministically(std::span<const double>(blockSumsScratch.data() + blockCount, blockCount));
}

void computePlatenessMetrics(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                             std::span<const float> strainRateInvariants, double& platenessMetricOut,
                             double& rigidInteriorAreaFractionOut) {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    double totalSolidAngle = 0.0;
    double totalStrainAreaIntegral = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        totalSolidAngle += solidAngle;
        totalStrainAreaIntegral += solidAngle * static_cast<double>(strainRateInvariants[cellIndex]);
    }
    if (!(totalSolidAngle > 0.0) || !(totalStrainAreaIntegral > 0.0)) {
        platenessMetricOut = 0.0;
        rigidInteriorAreaFractionOut = 0.0;
        return;
    }

    const double meanStrainRate = totalStrainAreaIntegral / totalSolidAngle;
    const double rigidThreshold = 0.5 * meanStrainRate;
    double rigidSolidAngle = 0.0;

    // 2-pass 16-bit stable radix sort on IEEE-754 descending float keys reproduces std::sort(rate desc, cell asc)
    // bit-identically in O(N) linear passes instead of indirect O(N log N) random gathers.
    struct DescendingStrainKeyCell {
        std::uint32_t descendingKey = 0U;
        std::uint32_t cellIndex = 0U;
    };

    std::vector<DescendingStrainKeyCell> entries(cellCount);
    std::vector<std::uint32_t> lowCounts(65536U, 0U);
    std::vector<std::uint32_t> highCounts(65536U, 0U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const float rate = strainRateInvariants[cellIndex];
        if (static_cast<double>(rate) < rigidThreshold) {
            rigidSolidAngle += surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        }
        const float canonicalRate = (rate == 0.0F) ? 0.0F : rate;
        const std::uint32_t rawBits = std::bit_cast<std::uint32_t>(canonicalRate);
        const std::uint32_t ascendingKey = ((rawBits & 0x80000000U) != 0U) ? ~rawBits : (rawBits ^ 0x80000000U);
        const std::uint32_t descendingKey = ~ascendingKey;
        entries[cellIndex] = DescendingStrainKeyCell{.descendingKey = descendingKey, .cellIndex = cellIndex};
        ++lowCounts[descendingKey & 0xFFFFU];
        ++highCounts[descendingKey >> 16U];
    }
    rigidInteriorAreaFractionOut = std::clamp(rigidSolidAngle / totalSolidAngle, 0.0, 1.0);

    std::uint32_t runningLow = 0U;
    std::uint32_t runningHigh = 0U;
    for (std::size_t bucket = 0U; bucket < 65536U; ++bucket) {
        const std::uint32_t lowBucketCount = lowCounts[bucket];
        lowCounts[bucket] = runningLow;
        runningLow += lowBucketCount;
        const std::uint32_t highBucketCount = highCounts[bucket];
        highCounts[bucket] = runningHigh;
        runningHigh += highBucketCount;
    }

    std::vector<DescendingStrainKeyCell> scratchEntries(cellCount);
    for (const auto& entry : entries) {
        scratchEntries[lowCounts[entry.descendingKey & 0xFFFFU]++] = entry;
    }
    for (const auto& entry : scratchEntries) {
        entries[highCounts[entry.descendingKey >> 16U]++] = entry;
    }

    const double targetStrainIntegral = 0.80 * totalStrainAreaIntegral;
    double cumulativeStrain = 0.0;
    double cumulativeSolidAngle = 0.0;
    for (const auto& entry : entries) {
        const std::uint32_t cellIndex = entry.cellIndex;
        const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        const double cellContribution = solidAngle * static_cast<double>(strainRateInvariants[cellIndex]);
        if (cumulativeStrain + cellContribution >= targetStrainIntegral && cellContribution > 0.0) {
            const double remainingFraction = (targetStrainIntegral - cumulativeStrain) / cellContribution;
            cumulativeSolidAngle += solidAngle * std::clamp(remainingFraction, 0.0, 1.0);
            break;
        }
        cumulativeStrain += cellContribution;
        cumulativeSolidAngle += solidAngle;
    }
    const double areaFractionForEightyPercentStrain = std::clamp(cumulativeSolidAngle / totalSolidAngle, 0.0, 1.0);
    platenessMetricOut = std::clamp(1.0 - areaFractionForEightyPercentStrain, 0.0, 1.0);
}

std::vector<double> refreshSurfaceSkinTemperaturesAndAggregateColumns(
    std::span<const double> columnStefanSkinTemperaturesKelvin, CrustalSurfaceState& stateInOut,
    const SpeciesPropertyLookup* lookup, core::WorkQueue* workQueue) {
    std::vector<double> aggregatedColumnTemperatures(columnStefanSkinTemperaturesKelvin.begin(),
                                                     columnStefanSkinTemperaturesKelvin.end());
    if (stateInOut.cellCount == 0U || stateInOut.subdivisionLevel == 0U) {
        return aggregatedColumnTemperatures;
    }
    const auto hierarchy = sphericalMultigrid::acquireSphericalGridHierarchy(stateInOut.subdivisionLevel);
    const auto mapping = sphericalMultigrid::acquireMantleToSurfaceGridMapping(stateInOut.mantleSubdivisionLevel,
                                                                               stateInOut.subdivisionLevel);
    if (!hierarchy || !mapping || hierarchy->gridsByLevel.empty() ||
        mapping->mantleColumnCount != columnStefanSkinTemperaturesKelvin.size()) {
        return aggregatedColumnTemperatures;
    }

    constexpr double stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth = 5.670374419e-8;
    constexpr double fallbackThermalEmissivity = 0.92;
    const auto& surfaceGrid = *hierarchy->gridsByLevel.back();
    const std::uint32_t cellCount = stateInOut.cellCount;
    const auto& capCells = stateInOut.layerMultiSpeciesInventories[surfaceCapLayerIndex].cellIndices;

    constexpr std::uint32_t skinCellChunkSize = 4096U;
    const std::size_t cellChunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(cellCount) + skinCellChunkSize - 1U) / skinCellChunkSize);
    dispatchLinearAlgebraChunks(cellChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * skinCellChunkSize);
        const std::uint32_t endCell = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginCell) + skinCellChunkSize, cellCount));
        std::size_t capCursor = findStratigraphyInventoryCursorStart(capCells, beginCell);
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
            const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
            const double stefanSkin = stencilWeights[0] * columnStefanSkinTemperaturesKelvin[stencilColumns[0]] +
                                      stencilWeights[1] * columnStefanSkinTemperaturesKelvin[stencilColumns[1]] +
                                      stencilWeights[2] * columnStefanSkinTemperaturesKelvin[stencilColumns[2]];
            const double baselineSkin = std::max(stefanSkin, 1.0);
            const double surfaceFluidFlux =
                std::max(static_cast<double>(stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]), 0.0);
            double effectiveSkin = baselineSkin;
            if (surfaceFluidFlux > 0.0) {
                double thermalEmissivity = fallbackThermalEmissivity;
                if (lookup != nullptr) {
                    const std::uint32_t capSlot = advanceStratigraphyInventoryCursor(capCells, capCursor, cellIndex);
                    thermalEmissivity = computeLayerThermalPropertiesWithSlot(stateInOut, *lookup, surfaceCapLayerIndex,
                                                                              cellIndex, capSlot, true)
                                            .thermalEmissivity;
                }
                const double radiantFourth =
                    computeFourthPowerValue(baselineSkin) +
                    surfaceFluidFlux / (thermalEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth);
                effectiveSkin = std::sqrt(std::sqrt(radiantFourth));
            }
            stateInOut.surfaceSkinTemperatureKelvin[cellIndex] = static_cast<float>(effectiveSkin);
        }
    });

    const std::uint32_t columnCount = mapping->mantleColumnCount;
    constexpr std::uint32_t columnChunkSize = 512U;
    const std::size_t columnChunkCount =
        std::max<std::size_t>(1U, (static_cast<std::size_t>(columnCount) + columnChunkSize - 1U) / columnChunkSize);
    dispatchLinearAlgebraChunks(columnChunkCount, workQueue, [&](std::size_t chunkIndex) noexcept {
        const std::uint32_t beginColumn = static_cast<std::uint32_t>(chunkIndex * columnChunkSize);
        const std::uint32_t endColumn = static_cast<std::uint32_t>(
            std::min<std::size_t>(static_cast<std::size_t>(beginColumn) + columnChunkSize, columnCount));
        for (std::uint32_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::uint32_t childBegin = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex];
            const std::uint32_t childEnd = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
            double weightedFourth = 0.0;
            double solidAngleSum = 0.0;
            for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
                const std::uint32_t childCell = mapping->surfaceChildrenByMantleColumn[slot];
                const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[childCell];
                weightedFourth +=
                    solidAngle *
                    computeFourthPowerValue(static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[childCell]));
                solidAngleSum += solidAngle;
            }
            if (solidAngleSum > 0.0 && weightedFourth > 0.0) {
                aggregatedColumnTemperatures[columnIndex] = std::sqrt(std::sqrt(weightedFourth / solidAngleSum));
            }
        }
    });
    return aggregatedColumnTemperatures;
}

} // namespace derivean::simulation::crustalSurface
