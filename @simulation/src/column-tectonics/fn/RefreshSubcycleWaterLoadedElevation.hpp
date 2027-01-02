// Cohesive safeguarded bracketed Newton-secant-bisection hydrostatic water-load elevation refresh (267 lines).
#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

// Computes the total authoritative planetary liquid water volume [m^3] without mutating waterMassKilograms.
[[nodiscard]] inline double computeAuthoritativeLiquidWaterVolumeCubicMeters(
    const planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWaterMass(chunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWaterMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double columnWater = columns.waterMassKilograms[cellIndex];
                if (columnWater > 0.0) {
                    world::accumulate(localWaterMass, columnWater);
                }
            }
            chunkWaterMass[chunkIndex] = world::combined(localWaterMass);
        });
    const double totalWaterMassKilograms =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkWaterMass.data(), chunkCount));
    return totalWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
}

// Refreshes columns.elevationMeters during multi-subcycle tectonic stepping using hydrostatic Airy ocean equilibrium
// against authoritativeWaterVolumeCubicMeters without mutating waterMassKilograms via safeguarded bracketed
// Newton-secant-bisection (< 1e-10 m sea-level precision in ~5-8 iterations).
inline void refreshSubcycleWaterLoadedElevation(planetColumns::PlanetColumns& columns,
                                                double authoritativeWaterVolumeCubicMeters,
                                                std::vector<double>& dryElevationScratch,
                                                core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U || !std::isfinite(authoritativeWaterVolumeCubicMeters) ||
        !(authoritativeWaterVolumeCubicMeters > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    dryElevationScratch.resize(cellCount);

    constexpr double inverseWaterDensity = 1.0 / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    constexpr double waterLoadFactor = planetColumns::referenceWaterDensityKilogramsPerCubicMeter /
                                       planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
    constexpr double inverseFreeboardFactor = 1.0 / (1.0 - waterLoadFactor);

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkMinimumDry(chunkCount, 1.0e30);
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumDry(chunkCount, -1.0e30);
    planetColumns::DeterministicChunkBuffer<double> chunkArea(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkAreaWeightedDry(chunkCount, 0.0);

    const bool hasInverseAreas = grid.cellInverseAreasPerSquareMeter.size() == cellCount;
    const double* inverseAreas = grid.cellInverseAreasPerSquareMeter.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = 1.0e30;
            double localMaximum = -1.0e30;
            world::CompensatedSum localArea{};
            world::CompensatedSum localAreaWeightedDry{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const double inverseArea = hasInverseAreas ? inverseAreas[cellIndex] : (1.0 / cellArea);
                const double staleWaterDepthMeters =
                    std::max(0.0, columns.waterMassKilograms[cellIndex]) * inverseArea * inverseWaterDensity;
                const double dryElevationMeters =
                    columns.elevationMeters[cellIndex] + waterLoadFactor * staleWaterDepthMeters;
                dryElevationScratch[cellIndex] = dryElevationMeters;
                localMinimum = std::min(localMinimum, dryElevationMeters);
                localMaximum = std::max(localMaximum, dryElevationMeters);
                world::accumulate(localArea, cellArea);
                world::accumulate(localAreaWeightedDry, cellArea * dryElevationMeters);
            }
            chunkMinimumDry[chunkIndex] = localMinimum;
            chunkMaximumDry[chunkIndex] = localMaximum;
            chunkArea[chunkIndex] = world::combined(localArea);
            chunkAreaWeightedDry[chunkIndex] = world::combined(localAreaWeightedDry);
        });

    double minimumDryElevation = 1.0e30;
    double maximumDryElevation = -1.0e30;
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        minimumDryElevation = std::min(minimumDryElevation, chunkMinimumDry[chunkIndex]);
        maximumDryElevation = std::max(maximumDryElevation, chunkMaximumDry[chunkIndex]);
    }
    const double totalSurfaceArea = std::max(
        1.0, planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkArea.data(), chunkCount)));
    const double meanDryElevation =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkAreaWeightedDry.data(), chunkCount)) /
        totalSurfaceArea;

    double lowSeaLevel = minimumDryElevation;
    double highSeaLevel =
        maximumDryElevation + (1.0 - waterLoadFactor) * (authoritativeWaterVolumeCubicMeters / totalSurfaceArea);
    double equilibriumSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
    const double allWetSeaLevel =
        meanDryElevation + (1.0 - waterLoadFactor) * (authoritativeWaterVolumeCubicMeters / totalSurfaceArea);
    if (allWetSeaLevel >= maximumDryElevation) {
        equilibriumSeaLevel = allWetSeaLevel;
    } else {
        // Safeguarded bracketed Newton-secant-bisection hybrid on strictly increasing, convex, piecewise-linear V(z).
        constexpr std::uint32_t maximumSeaLevelIterations = 128U;
        constexpr double seaLevelToleranceMeters = 1.0e-10;
        double lowVolume = 0.0;
        double highVolume = 0.0;
        bool hasHighVolume = false;
        double candidateSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
        double previousBracketWidth = highSeaLevel - lowSeaLevel;
        std::uint32_t consecutiveNonBisectionSteps = 0U;

        planetColumns::DeterministicChunkBuffer<double> chunkCandidateVolume(chunkCount, 0.0);
        planetColumns::DeterministicChunkBuffer<double> chunkCandidateWetArea(chunkCount, 0.0);
        double* candidateVolumeData = chunkCandidateVolume.data();
        double* candidateWetAreaData = chunkCandidateWetArea.data();
        const double* dryElevationData = dryElevationScratch.data();
        const double* cellAreaData = grid.cellAreasSquareMeters.data();
        core::WorkQueue* newtonWorkQueue = (cellCount >= 4096U) ? workQueue : nullptr;

        for (std::uint32_t iteration = 0U; iteration < maximumSeaLevelIterations; ++iteration) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, newtonWorkQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum volumeSum{};
                    world::CompensatedSum wetAreaSum{};
                    for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                        const double freeboardGap = candidateSeaLevel - dryElevationData[cellIndex];
                        if (freeboardGap > 0.0) {
                            const double cellArea = cellAreaData[cellIndex];
                            world::accumulate(volumeSum, cellArea * (freeboardGap * inverseFreeboardFactor));
                            world::accumulate(wetAreaSum, cellArea);
                        }
                    }
                    candidateVolumeData[chunkIndex] = world::combined(volumeSum);
                    candidateWetAreaData[chunkIndex] = world::combined(wetAreaSum);
                });
            const double candidateVolume =
                planetColumns::sumDeterministicChunkTotals(std::span<const double>(candidateVolumeData, chunkCount));
            const double residualVolume = candidateVolume - authoritativeWaterVolumeCubicMeters;
            const double volumeSlope =
                planetColumns::sumDeterministicChunkTotals(std::span<const double>(candidateWetAreaData, chunkCount)) *
                inverseFreeboardFactor;
            if (residualVolume < 0.0) {
                lowSeaLevel = candidateSeaLevel;
                lowVolume = candidateVolume;
            } else {
                highSeaLevel = candidateSeaLevel;
                highVolume = candidateVolume;
                hasHighVolume = true;
            }
            const double bracketWidth = highSeaLevel - lowSeaLevel;
            if (residualVolume == 0.0) {
                equilibriumSeaLevel = candidateSeaLevel;
                break;
            }
            if (bracketWidth <= seaLevelToleranceMeters) {
                equilibriumSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
                break;
            }
            if (volumeSlope > 0.0 && residualVolume < 0.0 &&
                (-residualVolume) <= seaLevelToleranceMeters * volumeSlope) {
                // Convexity guarantees V'(z) >= volumeSlope for z >= candidateSeaLevel, bounding error <= 1e-10 m.
                equilibriumSeaLevel = candidateSeaLevel - (residualVolume / volumeSlope);
                break;
            }

            const double midpointSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
            const double interiorMargin = std::min(1.0e-12 * bracketWidth, 0.25 * seaLevelToleranceMeters);
            double nextCandidate = midpointSeaLevel;
            bool usedNonBisectionStep = false;
            if (consecutiveNonBisectionSteps < 2U || bracketWidth <= 0.5 * previousBracketWidth) {
                if (volumeSlope > 0.0) {
                    double newtonCandidate = candidateSeaLevel - (residualVolume / volumeSlope);
                    if (residualVolume > 0.0 && (highSeaLevel - newtonCandidate) <= 0.5 * seaLevelToleranceMeters) {
                        // Probe one half-tolerance below highSeaLevel to prove the bracket width <= 1e-10 m in 1 pass.
                        newtonCandidate = highSeaLevel - 0.5 * seaLevelToleranceMeters;
                    }
                    if (newtonCandidate > lowSeaLevel + interiorMargin &&
                        newtonCandidate < highSeaLevel - interiorMargin) {
                        nextCandidate = newtonCandidate;
                        usedNonBisectionStep = true;
                    }
                }
                if (!usedNonBisectionStep && hasHighVolume && highVolume > lowVolume) {
                    const double secantFraction =
                        (authoritativeWaterVolumeCubicMeters - lowVolume) / (highVolume - lowVolume);
                    const double secantCandidate = lowSeaLevel + secantFraction * bracketWidth;
                    if (secantCandidate > lowSeaLevel + interiorMargin &&
                        secantCandidate < highSeaLevel - interiorMargin) {
                        nextCandidate = secantCandidate;
                        usedNonBisectionStep = true;
                    }
                }
            }
            if (usedNonBisectionStep) {
                ++consecutiveNonBisectionSteps;
                if (bracketWidth <= 0.5 * previousBracketWidth) {
                    previousBracketWidth = bracketWidth;
                    consecutiveNonBisectionSteps = 1U;
                }
            } else {
                previousBracketWidth = bracketWidth;
                consecutiveNonBisectionSteps = 0U;
            }
            candidateSeaLevel = nextCandidate;
            equilibriumSeaLevel = 0.5 * (lowSeaLevel + highSeaLevel);
        }
    }

    planetColumns::DeterministicChunkBuffer<double> chunkWeightedElevation(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSolidAngle(chunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localWeightedElevation{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double dryElevationMeters = dryElevationScratch[cellIndex];
                const double equilibriumWaterDepthMeters =
                    std::max(0.0, equilibriumSeaLevel - dryElevationMeters) * inverseFreeboardFactor;
                const double loadedElevationMeters = dryElevationMeters - waterLoadFactor * equilibriumWaterDepthMeters;
                columns.elevationMeters[cellIndex] = loadedElevationMeters;
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localWeightedElevation, solidAngle * loadedElevationMeters);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedElevation[chunkIndex] = world::combined(localWeightedElevation);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });

    const double totalSolidAngle =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkSolidAngle.data(), chunkCount));
    const double meanLoadedElevationMeters =
        totalSolidAngle > 0.0 ? (planetColumns::sumDeterministicChunkTotals(
                                     std::span<const double>(chunkWeightedElevation.data(), chunkCount)) /
                                 totalSolidAngle)
                              : 0.0;
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                columns.elevationMeters[cellIndex] -= meanLoadedElevationMeters;
            }
        });
}

} // namespace derivean::simulation::columnTectonics::detail
