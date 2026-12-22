#pragma once

#include "column-aeolian/constant/ColumnAeolianConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnAeolian {

// Smooth subaerial exposure factor [0, 1] gating dry aeolian transport & crater abrasion against ocean/sea-ice
// submersion. Returns exact 1.0 ONLY when seaLevelElevationMeters == -infinity (dry-planet sentinel with no condensed
// surface water), exact 0.0 for any other non-finite sea level (+infinity or NaN) or any column at or below sea level
// (liquid ocean or frozen sea-ice cover), and a smooth C^1 Hermite shoreline taper across
// [0, aeolianCoastalShorelineTaperMeters].
[[nodiscard]] inline double computeSubaerialShorelineExposureFactor(double elevationMeters,
                                                                    double seaLevelElevationMeters) noexcept {
    if (seaLevelElevationMeters == -std::numeric_limits<double>::infinity()) {
        return 1.0;
    }
    if (!std::isfinite(seaLevelElevationMeters)) {
        return 0.0;
    }
    const double freeboardMeters = elevationMeters - seaLevelElevationMeters;
    if (!(freeboardMeters > 0.0)) {
        return 0.0;
    }
    if (freeboardMeters >= aeolianCoastalShorelineTaperMeters) {
        return 1.0;
    }
    const double normalized = freeboardMeters / aeolianCoastalShorelineTaperMeters;
    return normalized * normalized * (3.0 - 2.0 * normalized);
}

// Solves the exact hydrostatic global sea level [m] by hypsometric filling of columns.elevationMeters weighted by
// cellAreasSquareMeters for columns.atmosphere.condensedSurfaceWaterMassKilograms at liquid water density.
// Uses deterministic fixed-chunk compensated reductions and safeguarded convex piecewise-linear Newton-bisection so
// single-threaded and multi-threaded runs produce bitwise-identical sea levels. Returns -infinity when no condensed
// surface water is present.
[[nodiscard]] inline double computeHydrostaticSeaLevelElevationMeters(const planetColumns::PlanetColumns& columns,
                                                                      core::WorkQueue* workQueue = nullptr) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return -std::numeric_limits<double>::infinity();
    }
    const double condensedWaterMassKilograms = columns.atmosphere.condensedSurfaceWaterMassKilograms;
    if (!std::isfinite(condensedWaterMassKilograms) || !(condensedWaterMassKilograms > 0.0)) {
        return -std::numeric_limits<double>::infinity();
    }
    const double targetWaterVolumeCubicMeters =
        condensedWaterMassKilograms / planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    if (!std::isfinite(targetWaterVolumeCubicMeters) || !(targetWaterVolumeCubicMeters > 0.0)) {
        return -std::numeric_limits<double>::infinity();
    }

    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);

    struct ElevationExtentsChunk {
        double minimumElevationMeters = std::numeric_limits<double>::infinity();
        double maximumElevationMeters = -std::numeric_limits<double>::infinity();
        double totalAreaSquareMeters = 0.0;
    };

    struct SubmergedVolumeChunk {
        double volumeCubicMeters = 0.0;
        double wettedAreaSquareMeters = 0.0;
    };

    std::array<ElevationExtentsChunk, planetColumns::deterministicStackChunkCapacity> stackExtents{};
    std::vector<ElevationExtentsChunk> heapExtents;
    ElevationExtentsChunk* chunkExtents = stackExtents.data();
    std::array<SubmergedVolumeChunk, planetColumns::deterministicStackChunkCapacity> stackVolume{};
    std::vector<SubmergedVolumeChunk> heapVolume;
    SubmergedVolumeChunk* chunkVolume = stackVolume.data();
    if (chunkCount > planetColumns::deterministicStackChunkCapacity) {
        heapExtents.resize(chunkCount);
        chunkExtents = heapExtents.data();
        heapVolume.resize(chunkCount);
        chunkVolume = heapVolume.data();
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMinimum = std::numeric_limits<double>::infinity();
            double localMaximum = -std::numeric_limits<double>::infinity();
            world::CompensatedSum areaSum{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double elevation = columns.elevationMeters[cellIndex];
                localMinimum = std::min(localMinimum, elevation);
                localMaximum = std::max(localMaximum, elevation);
                world::accumulate(areaSum, std::max(grid.cellAreasSquareMeters[cellIndex], 0.0));
            }
            chunkExtents[chunkIndex] = ElevationExtentsChunk{
                .minimumElevationMeters = localMinimum,
                .maximumElevationMeters = localMaximum,
                .totalAreaSquareMeters = world::combined(areaSum),
            };
        });

    double globalMinimumElevationMeters = std::numeric_limits<double>::infinity();
    double globalMaximumElevationMeters = -std::numeric_limits<double>::infinity();
    world::CompensatedSum totalAreaSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        globalMinimumElevationMeters =
            std::min(globalMinimumElevationMeters, chunkExtents[chunkIndex].minimumElevationMeters);
        globalMaximumElevationMeters =
            std::max(globalMaximumElevationMeters, chunkExtents[chunkIndex].maximumElevationMeters);
        world::accumulate(totalAreaSum, chunkExtents[chunkIndex].totalAreaSquareMeters);
    }
    const double totalAreaSquareMeters = world::combined(totalAreaSum);
    if (!(totalAreaSquareMeters > 0.0) || !std::isfinite(globalMinimumElevationMeters) ||
        !std::isfinite(globalMaximumElevationMeters)) {
        return -std::numeric_limits<double>::infinity();
    }

    const auto evaluateSubmergedVolumeAndArea = [&](double trialSeaLevelMeters) -> SubmergedVolumeChunk {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localVolume{};
                world::CompensatedSum localWettedArea{};
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    const double waterDepthMeters = trialSeaLevelMeters - columns.elevationMeters[cellIndex];
                    if (waterDepthMeters > 0.0) {
                        const double cellArea = std::max(grid.cellAreasSquareMeters[cellIndex], 0.0);
                        world::accumulate(localVolume, cellArea * waterDepthMeters);
                        world::accumulate(localWettedArea, cellArea);
                    }
                }
                chunkVolume[chunkIndex] = SubmergedVolumeChunk{
                    .volumeCubicMeters = world::combined(localVolume),
                    .wettedAreaSquareMeters = world::combined(localWettedArea),
                };
            });
        world::CompensatedSum totalVolume{};
        world::CompensatedSum totalWettedArea{};
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            world::accumulate(totalVolume, chunkVolume[chunkIndex].volumeCubicMeters);
            world::accumulate(totalWettedArea, chunkVolume[chunkIndex].wettedAreaSquareMeters);
        }
        return SubmergedVolumeChunk{
            .volumeCubicMeters = world::combined(totalVolume),
            .wettedAreaSquareMeters = world::combined(totalWettedArea),
        };
    };

    // Exact closed-form sea level whenever condensed ocean volume submerges the entire planetary relief.
    const SubmergedVolumeChunk fullReliefSample = evaluateSubmergedVolumeAndArea(globalMaximumElevationMeters);
    if (targetWaterVolumeCubicMeters >= fullReliefSample.volumeCubicMeters ||
        !(globalMaximumElevationMeters > globalMinimumElevationMeters)) {
        return globalMaximumElevationMeters +
               ((targetWaterVolumeCubicMeters - fullReliefSample.volumeCubicMeters) / totalAreaSquareMeters);
    }

    double lowerElevationMeters = globalMinimumElevationMeters;
    double upperElevationMeters = globalMaximumElevationMeters;
    const double meanWaterDepthMeters = targetWaterVolumeCubicMeters / totalAreaSquareMeters;
    const double shallowInitialGuessMeters = globalMinimumElevationMeters + meanWaterDepthMeters;
    double trialElevationMeters =
        (std::isfinite(shallowInitialGuessMeters) && shallowInitialGuessMeters > lowerElevationMeters &&
         shallowInitialGuessMeters < upperElevationMeters)
            ? shallowInitialGuessMeters
            : (0.5 * (lowerElevationMeters + upperElevationMeters));
    double previousBracketSpanMeters = upperElevationMeters - lowerElevationMeters;
    double bestElevationMeters = trialElevationMeters;
    double bestAbsoluteVolumeResidualCubicMeters = std::numeric_limits<double>::infinity();
    std::uint32_t stagnantNewtonSteps = 0U;
    bool previousStepUsedNewton = false;
    const double elevationToleranceMeters =
        1.0e-12 * std::max(globalMaximumElevationMeters - globalMinimumElevationMeters, 1.0);
    const double volumeToleranceCubicMeters = 1.0e-12 * targetWaterVolumeCubicMeters;

    for (std::uint32_t iterationIndex = 0U; iterationIndex < 48U; ++iterationIndex) {
        const SubmergedVolumeChunk sample = evaluateSubmergedVolumeAndArea(trialElevationMeters);
        const double volumeResidualCubicMeters = sample.volumeCubicMeters - targetWaterVolumeCubicMeters;
        const double absoluteVolumeResidualCubicMeters = std::abs(volumeResidualCubicMeters);
        if (absoluteVolumeResidualCubicMeters < bestAbsoluteVolumeResidualCubicMeters) {
            bestAbsoluteVolumeResidualCubicMeters = absoluteVolumeResidualCubicMeters;
            bestElevationMeters = trialElevationMeters;
        }
        if (absoluteVolumeResidualCubicMeters <= volumeToleranceCubicMeters) {
            return trialElevationMeters;
        }
        if (volumeResidualCubicMeters > 0.0) {
            upperElevationMeters = trialElevationMeters;
        } else {
            lowerElevationMeters = trialElevationMeters;
        }
        const double bracketSpanMeters = upperElevationMeters - lowerElevationMeters;
        if (bracketSpanMeters <= elevationToleranceMeters) {
            return bestElevationMeters;
        }
        if (previousStepUsedNewton) {
            if (bracketSpanMeters > 0.75 * previousBracketSpanMeters) {
                ++stagnantNewtonSteps;
            } else {
                stagnantNewtonSteps = 0U;
            }
        } else {
            stagnantNewtonSteps = 0U;
        }
        previousBracketSpanMeters = bracketSpanMeters;

        double nextElevationMeters = 0.5 * (lowerElevationMeters + upperElevationMeters);
        bool usedNewtonStep = false;
        if (stagnantNewtonSteps >= 2U) {
            stagnantNewtonSteps = 0U;
        } else if (sample.wettedAreaSquareMeters > 0.0) {
            const double newtonCandidateMeters =
                trialElevationMeters - (volumeResidualCubicMeters / sample.wettedAreaSquareMeters);
            if (std::isfinite(newtonCandidateMeters) && newtonCandidateMeters > lowerElevationMeters &&
                newtonCandidateMeters < upperElevationMeters) {
                nextElevationMeters = newtonCandidateMeters;
                usedNewtonStep = true;
            } else if (newtonCandidateMeters == trialElevationMeters) {
                const double adjacentElevationMeters =
                    std::nextafter(trialElevationMeters,
                                   volumeResidualCubicMeters > 0.0 ? lowerElevationMeters : upperElevationMeters);
                if (adjacentElevationMeters > lowerElevationMeters && adjacentElevationMeters < upperElevationMeters) {
                    nextElevationMeters = adjacentElevationMeters;
                    usedNewtonStep = true;
                }
            }
        }
        if (!(nextElevationMeters > lowerElevationMeters && nextElevationMeters < upperElevationMeters)) {
            return bestElevationMeters;
        }
        previousStepUsedNewton = usedNewtonStep;
        trialElevationMeters = nextElevationMeters;
    }

    return bestElevationMeters;
}

} // namespace derivean::simulation::columnAeolian
