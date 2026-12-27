#pragma once

#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/schema/PlateVelocityWorkspace.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnTectonics::detail {

// Propagates hydrous/thermal overriding-plate back-arc weakening 1-2+ rings (~150-350 km geodesic distance) behind
// active subduction trenches (Hyndman, Currie & Mazzotti 2005; Currie & Hyndman 2006) via synchronous double-buffered
// Jacobi passes so continent-continent edges behind active trenches localize Andean-style cordilleran shortening with
// exact 1T == NT bitwise parity and resolution independence across L4..L7.
inline bool propagateOverridingBackArcWeakening(const planetColumns::PlanetColumns& columns,
                                                const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                                PlateVelocityWorkspace& workspace, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    workspace.cellBackArcWeakening.assign(cellCount, 0.0);
    workspace.cellBackArcSourceStrength.assign(cellCount, 0.0);
    workspace.cellBackArcSourceStrengthScratch.resize(cellCount);
    workspace.cellBackArcTrenchMidpoint.assign(cellCount, core::Vector3Double{});
    workspace.cellBackArcTrenchMidpointScratch.resize(cellCount);
    workspace.chunkHasActiveTrench.assign(cellChunkCount, 0U);

    const std::uint32_t* incidentNeighbors = compactGeometry.cellIncidentNeighbors.data();
    const double* slabLoadPointer = columns.slabPullLoadKilogramsPerSquareMeter.data();
    const double* basaltThicknessPointer = columns.basaltThicknessMeters.data();
    const double* felsicThicknessPointer = columns.felsicThicknessMeters.data();

    // Pass 1: Identify overriding-plate margin cells directly adjacent to negatively buoyant subducting slabs.
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            std::uint8_t localHasActiveTrench = 0U;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double selfSlabLoad = slabLoadPointer[cellIndex];
                const double selfExcess =
                    std::max(0.0, basaltThicknessPointer[cellIndex] - equilibriumRidgeBasaltThicknessMeters) +
                    felsicThicknessPointer[cellIndex];
                if (!(selfExcess > 0.0)) {
                    continue;
                }
                const double selfExcessWeight = selfExcess / (selfExcess + gpeStabilizationExcessCrustHalfScaleMeters);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                const std::size_t baseSlot = cellIndex * 6U;
                double bestTrenchContrast = 0.0;
                std::uint32_t bestSubductingNeighbor = cellCount;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t neighborIndex = incidentNeighbors[baseSlot + slot];
                    const double neighborSlabLoad = slabLoadPointer[neighborIndex];
                    if (!(neighborSlabLoad > selfSlabLoad) || !(neighborSlabLoad > 1.0)) {
                        continue;
                    }
                    const double neighborSlabWeight = neighborSlabLoad / (neighborSlabLoad + 5.0e5);
                    const double contrast = neighborSlabWeight * selfExcessWeight;
                    if (contrast > bestTrenchContrast ||
                        (contrast == bestTrenchContrast && neighborIndex < bestSubductingNeighbor)) {
                        bestTrenchContrast = contrast;
                        bestSubductingNeighbor = neighborIndex;
                    }
                }
                if (bestTrenchContrast > 0.0 && bestSubductingNeighbor < cellCount) {
                    const core::Vector3Double rawMidpoint =
                        core::addVectors(grid.cellDirections[cellIndex], grid.cellDirections[bestSubductingNeighbor]);
                    const double midpointLength = core::computeVectorLength(rawMidpoint);
                    workspace.cellBackArcSourceStrength[cellIndex] = bestTrenchContrast;
                    workspace.cellBackArcWeakening[cellIndex] = bestTrenchContrast;
                    workspace.cellBackArcTrenchMidpoint[cellIndex] =
                        midpointLength > 1.0e-12 ? core::scaleVector(rawMidpoint, 1.0 / midpointLength)
                                                 : grid.cellDirections[cellIndex];
                    localHasActiveTrench = 1U;
                }
            }
            workspace.chunkHasActiveTrench[chunkIndex] = localHasActiveTrench;
        });

    bool hasAnyActiveTrench = false;
    for (const std::uint8_t flag : workspace.chunkHasActiveTrench) {
        if (flag != 0U) {
            hasAnyActiveTrench = true;
            break;
        }
    }
    if (!hasAnyActiveTrench) {
        return false;
    }

    const double planetRadiusMeters = std::max(grid.planetRadiusMeters, 1.0);
    const double meanCellSpacingMeters =
        std::sqrt((8.0 * std::numbers::pi) / (1.7320508075688772935 * static_cast<double>(cellCount))) *
        planetRadiusMeters;
    const std::uint32_t propagationHopCount = static_cast<std::uint32_t>(
        std::clamp(std::ceil(backArcWeakeningOuterDistanceMeters / std::max(meanCellSpacingMeters, 1.0)), 1.0, 6.0));
    if (meanCellSpacingMeters >= backArcWeakeningOuterDistanceMeters) {
        return true;
    }

    // Synchronous read-only double-buffered geodesic propagation into overriding-plate interior cells within
    // backArcWeakeningOuterDistanceMeters (~350 km), strictly excluding dense subducting oceanic plates.
    std::vector<double> weakeningScratch(cellCount, 0.0);
    for (std::uint32_t hop = 0U; hop < propagationHopCount; ++hop) {
        const double* currentWeakening = workspace.cellBackArcWeakening.data();
        const double* currentSourceStrength = workspace.cellBackArcSourceStrength.data();
        const core::Vector3Double* currentMidpoints = workspace.cellBackArcTrenchMidpoint.data();
        double* nextWeakening = weakeningScratch.data();
        double* nextSourceStrength = workspace.cellBackArcSourceStrengthScratch.data();
        core::Vector3Double* nextMidpoints = workspace.cellBackArcTrenchMidpointScratch.data();

        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, workQueue,
            [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                    double bestWeakening = currentWeakening[cellIndex];
                    double bestSourceStrength = currentSourceStrength[cellIndex];
                    core::Vector3Double bestMidpoint = currentMidpoints[cellIndex];

                    const double selfSlabLoad = slabLoadPointer[cellIndex];
                    const double selfExcess =
                        std::max(0.0, basaltThicknessPointer[cellIndex] - equilibriumRidgeBasaltThicknessMeters) +
                        felsicThicknessPointer[cellIndex];
                    const bool isOverridingCandidate = (selfSlabLoad <= 5.0e4) && (selfExcess > 0.0);
                    if (isOverridingCandidate) {
                        const auto& cellDirection = grid.cellDirections[cellIndex];
                        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                        const std::size_t baseSlot = cellIndex * 6U;
                        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                            const std::uint32_t neighborIndex = incidentNeighbors[baseSlot + slot];
                            const double neighborSourceStrength = currentSourceStrength[neighborIndex];
                            if (!(neighborSourceStrength > 0.0)) {
                                continue;
                            }
                            const auto& trenchMidpoint = currentMidpoints[neighborIndex];
                            const double cosineAngle =
                                std::clamp(core::computeDotProduct(cellDirection, trenchMidpoint), -1.0, 1.0);
                            const double geodesicDistanceMeters = planetRadiusMeters * std::acos(cosineAngle);
                            if (!(geodesicDistanceMeters < backArcWeakeningOuterDistanceMeters)) {
                                continue;
                            }
                            const double distanceKernel =
                                1.0 - math::evaluateSmoothStep(backArcWeakeningInnerDistanceMeters,
                                                               backArcWeakeningOuterDistanceMeters,
                                                               geodesicDistanceMeters);
                            const double candidateWeakening = neighborSourceStrength * distanceKernel;
                            if (candidateWeakening > bestWeakening) {
                                bestWeakening = candidateWeakening;
                                bestSourceStrength = neighborSourceStrength;
                                bestMidpoint = trenchMidpoint;
                            }
                        }
                    }

                    nextWeakening[cellIndex] = bestWeakening;
                    nextSourceStrength[cellIndex] = bestSourceStrength;
                    nextMidpoints[cellIndex] = bestMidpoint;
                }
            });

        workspace.cellBackArcWeakening.swap(weakeningScratch);
        workspace.cellBackArcSourceStrength.swap(workspace.cellBackArcSourceStrengthScratch);
        workspace.cellBackArcTrenchMidpoint.swap(workspace.cellBackArcTrenchMidpointScratch);
    }
    return true;
}

} // namespace derivean::simulation::columnTectonics::detail
