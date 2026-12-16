#include "crustal-surface/fn/ThinShellLinearAlgebra.hpp"

#include "crustal-surface/fn/CrustalStratigraphyHelpers.hpp"
#include "crustal-surface/fn/DistributeBuoyantFluidByPermeability.hpp"
#include "crustal-surface/fn/EvolveCrustalSurface.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "spherical-multigrid/fn/AcquireSphericalGridHierarchy.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>

namespace derivean::simulation::crustalSurface {

double computeDeterministicInnerProduct(std::span<const double> leftVector, std::span<const double> rightVector,
                                        std::vector<double>& blockSumsScratch, core::WorkQueue* workQueue) {
    constexpr std::size_t blockSize = 256U;
    const std::size_t count = leftVector.size();
    const std::size_t blockCount = (count + blockSize - 1U) / blockSize;
    blockSumsScratch.resize(blockCount);

    const double* leftData = leftVector.data();
    const double* rightData = rightVector.data();
    const auto computeBlock = [&](std::size_t blockIndex) noexcept {
        const std::size_t beginIndex = blockIndex * blockSize;
        const std::size_t endIndex = std::min(beginIndex + blockSize, count);
        double localSum = 0.0;
        for (std::size_t index = beginIndex; index < endIndex; ++index) {
            localSum += leftData[index] * rightData[index];
        }
        blockSumsScratch[blockIndex] = localSum;
    };

    if (workQueue != nullptr && blockCount >= 8U) {
        workQueue->runBatch(blockCount, computeBlock);
    } else {
        for (std::size_t blockIndex = 0U; blockIndex < blockCount; ++blockIndex) {
            computeBlock(blockIndex);
        }
    }

    world::CompensatedSum totalSum{};
    for (double blockSum : blockSumsScratch) {
        world::accumulate(totalSum, blockSum);
    }
    return world::combined(totalSum);
}

void multiplyTangentBlockOperator(const sphericalMultigrid::TangentBlockMatrixView& matrix,
                                  std::span<const double> inputVector, std::span<double> outputVector,
                                  core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = matrix.cellCount;
    const auto multiplyRange = [&](std::uint32_t beginCell, std::uint32_t endCell) noexcept {
        for (std::uint32_t cellIndex = beginCell; cellIndex < endCell; ++cellIndex) {
            const auto& diagonal = matrix.diagonalBlocks[cellIndex];
            const double inputEast = inputVector[2U * cellIndex];
            const double inputNorth = inputVector[2U * cellIndex + 1U];
            double accumulatorEast = diagonal[0] * inputEast + diagonal[1] * inputNorth;
            double accumulatorNorth = diagonal[2] * inputEast + diagonal[3] * inputNorth;
            const std::size_t rowBegin = matrix.rowOffsets[cellIndex];
            const std::size_t rowEnd = matrix.rowOffsets[cellIndex + 1U];
            for (std::size_t slot = rowBegin; slot < rowEnd; ++slot) {
                const std::uint32_t neighbor = matrix.neighborCells[slot];
                const auto& offDiagonal = matrix.offDiagonalBlocks[slot];
                const double neighborEast = inputVector[2U * neighbor];
                const double neighborNorth = inputVector[2U * neighbor + 1U];
                accumulatorEast += offDiagonal[0] * neighborEast + offDiagonal[1] * neighborNorth;
                accumulatorNorth += offDiagonal[2] * neighborEast + offDiagonal[3] * neighborNorth;
            }
            outputVector[2U * cellIndex] = accumulatorEast;
            outputVector[2U * cellIndex + 1U] = accumulatorNorth;
        }
    };

    constexpr std::uint32_t chunkSize = 1024U;
    if (workQueue != nullptr && cellCount >= 2U * chunkSize) {
        const std::size_t chunkCount = (static_cast<std::size_t>(cellCount) + chunkSize - 1U) / chunkSize;
        workQueue->runBatch(chunkCount, [&](std::size_t chunkIndex) {
            const std::uint32_t beginCell = static_cast<std::uint32_t>(chunkIndex * chunkSize);
            const std::uint32_t endCell =
                static_cast<std::uint32_t>(std::min<std::size_t>(beginCell + chunkSize, cellCount));
            multiplyRange(beginCell, endCell);
        });
    } else {
        multiplyRange(0U, cellCount);
    }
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
    std::vector<std::uint32_t> sortedCells(cellCount);
    std::iota(sortedCells.begin(), sortedCells.end(), 0U);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (static_cast<double>(strainRateInvariants[cellIndex]) < rigidThreshold) {
            rigidSolidAngle += surfaceGrid.cellSolidAnglesSteradians[cellIndex];
        }
    }
    rigidInteriorAreaFractionOut = std::clamp(rigidSolidAngle / totalSolidAngle, 0.0, 1.0);

    std::sort(sortedCells.begin(), sortedCells.end(), [&](std::uint32_t leftCell, std::uint32_t rightCell) noexcept {
        const float leftRate = strainRateInvariants[leftCell];
        const float rightRate = strainRateInvariants[rightCell];
        if (leftRate != rightRate) {
            return leftRate > rightRate;
        }
        return leftCell < rightCell;
    });

    const double targetStrainIntegral = 0.80 * totalStrainAreaIntegral;
    double cumulativeStrain = 0.0;
    double cumulativeSolidAngle = 0.0;
    for (std::uint32_t cellIndex : sortedCells) {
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
    const SpeciesPropertyLookup* lookup) {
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
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& stencilColumns = mapping->barycentricMantleColumns[cellIndex];
        const auto& stencilWeights = mapping->barycentricMantleWeights[cellIndex];
        double stefanSkin = 0.0;
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            stefanSkin += stencilWeights[corner] * columnStefanSkinTemperaturesKelvin[stencilColumns[corner]];
        }
        const double baselineSkin = std::max(stefanSkin, 1.0);
        const double surfaceFluidFlux =
            std::max(static_cast<double>(stateInOut.surfaceFluidHeatFluxWattsPerSquareMeter[cellIndex]), 0.0);
        const double thermalEmissivity =
            (surfaceFluidFlux > 0.0 && lookup != nullptr)
                ? computeLayerThermalProperties(stateInOut, *lookup, surfaceCapLayerIndex, cellIndex).thermalEmissivity
                : fallbackThermalEmissivity;
        const double effectiveSkin =
            surfaceFluidFlux > 0.0
                ? std::pow(computeFourthPowerValue(baselineSkin) +
                               surfaceFluidFlux /
                                   (thermalEmissivity * stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth),
                           0.25)
                : baselineSkin;
        stateInOut.surfaceSkinTemperatureKelvin[cellIndex] = static_cast<float>(effectiveSkin);
    }

    for (std::uint32_t columnIndex = 0U; columnIndex < mapping->mantleColumnCount; ++columnIndex) {
        const std::uint32_t childBegin = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex];
        const std::uint32_t childEnd = mapping->surfaceChildrenOffsetsByMantleColumn[columnIndex + 1U];
        double weightedFourth = 0.0;
        double solidAngleSum = 0.0;
        for (std::uint32_t slot = childBegin; slot < childEnd; ++slot) {
            const std::uint32_t childCell = mapping->surfaceChildrenByMantleColumn[slot];
            const double solidAngle = surfaceGrid.cellSolidAnglesSteradians[childCell];
            weightedFourth += solidAngle * computeFourthPowerValue(
                                               static_cast<double>(stateInOut.surfaceSkinTemperatureKelvin[childCell]));
            solidAngleSum += solidAngle;
        }
        if (solidAngleSum > 0.0 && weightedFourth > 0.0) {
            aggregatedColumnTemperatures[columnIndex] = std::pow(weightedFourth / solidAngleSum, 0.25);
        }
    }
    return aggregatedColumnTemperatures;
}

} // namespace derivean::simulation::crustalSurface
