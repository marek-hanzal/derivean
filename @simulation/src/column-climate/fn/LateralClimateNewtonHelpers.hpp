#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/schema/LateralClimateHeatTransportWorkspace.hpp"
#include "column-climate/schema/LateralClimateThermalForcing.hpp"
#include "column-climate/schema/PlanetaryOceanCirculationField.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnClimate::detail {

[[nodiscard]] inline const LateralClimateSurfaceScan& resolveLateralClimateSurfaceScanAndSnow(
    const planetColumns::PlanetColumns& columns, const LateralClimateHeatTransportInputs& inputs,
    LateralClimateThermalForcing& forcing, LateralClimateSurfaceScan& scratchSurfaceScan, core::WorkQueue* workQueue,
    core::WorkQueue* activeWorkQueue) {
    const std::size_t cellCount = columns.columnCount();
    const LateralClimateSurfaceScan* surfaceScanPointer = nullptr;
    if (inputs.precomputedSurfaceScan != nullptr &&
        inputs.precomputedSurfaceScan->waterDepthMeters.size() == cellCount &&
        inputs.precomputedSurfaceScan->surfaceBoundaryHeightMeters.size() == cellCount) {
        surfaceScanPointer = inputs.precomputedSurfaceScan;
    }
    if (inputs.precomputedTerrestrialSnowCoverFraction.size() == cellCount) {
        forcing.terrestrialSnowCoverFraction.assign(inputs.precomputedTerrestrialSnowCoverFraction.begin(),
                                                    inputs.precomputedTerrestrialSnowCoverFraction.end());
    } else {
        static_cast<void>(evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
            columns, inputs.latitudeInsolationFactors, inputs.atmosphereActive,
            inputs.totalSpatialSurfaceWaterMassKilograms, forcing.terrestrialSnowCoverFraction, workQueue,
            surfaceScanPointer == nullptr ? &scratchSurfaceScan : nullptr, inputs.meanSurfaceTemperatureKelvin));
        if (surfaceScanPointer == nullptr) {
            surfaceScanPointer = &scratchSurfaceScan;
        }
    }
    if (surfaceScanPointer == nullptr) {
        scanLateralClimateSurfaceStateInto(columns, inputs.atmosphereActive, inputs.meanSurfaceTemperatureKelvin,
                                           inputs.totalSpatialSurfaceWaterMassKilograms, scratchSurfaceScan,
                                           activeWorkQueue);
        surfaceScanPointer = &scratchSurfaceScan;
    }
    return *surfaceScanPointer;
}

inline void prepareLateralClimateWorkspaceForSolve(LateralClimateHeatTransportWorkspace& activeWorkspace,
                                                   std::size_t cellCount, std::size_t edgeCount) {
    activeWorkspace.newtonSystem.rightHandSide.assign(cellCount, 0.0);
    activeWorkspace.newtonStepKelvin.assign(cellCount, 0.0);
    activeWorkspace.atmosphericEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.oceanEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.upwellingHeatFlux.assign(cellCount, 0.0);
    activeWorkspace.upwellingDamping.assign(cellCount, 0.0);
}

// Resolves the best available warm-start potential temperature: full-precision in-step workspace first, then
// committed PlanetColumns float warm-start across steps (strictly deterministic on replay and 1T == NT).
[[nodiscard]] inline bool resolveWarmStartPotentialTemperature(const planetColumns::PlanetColumns& columns,
                                                               const LateralClimateHeatTransportWorkspace* workspace,
                                                               std::vector<double>& fallbackWarmStartBuffer,
                                                               std::span<const double>& warmStartSpanOut) {
    const std::size_t cellCount = columns.columnCount();
    if (workspace != nullptr && workspace->warmStartPotentialTemperatureKelvin.size() == cellCount) {
        warmStartSpanOut = workspace->warmStartPotentialTemperatureKelvin;
        return true;
    }
    if (columns.climatePotentialTemperatureWarmStartKelvin.size() == cellCount) {
        const float* committedWarmStart = columns.climatePotentialTemperatureWarmStartKelvin.data();
        bool anyPositive = false;
        for (std::size_t index = 0U; index < cellCount; ++index) {
            if (committedWarmStart[index] > 0.0F && std::isfinite(committedWarmStart[index])) {
                anyPositive = true;
                break;
            }
        }
        if (anyPositive) {
            fallbackWarmStartBuffer.resize(cellCount);
            for (std::size_t index = 0U; index < cellCount; ++index) {
                const float value = committedWarmStart[index];
                fallbackWarmStartBuffer[index] =
                    (value > 0.0F && std::isfinite(value)) ? static_cast<double>(value) : 0.0;
            }
            warmStartSpanOut = fallbackWarmStartBuffer;
            return true;
        }
    }
    warmStartSpanOut = {};
    return false;
}

// Eisenstat & Walker (1996, SIAM J. Sci. Comput. 17:16-32) adaptive inexact Newton forcing term bounded in [1e-3,
// 1e-2]: keeps outer Newton error <= 1% * |dT| (so convergence at |dT| <= 1e-3 K guarantees <= 1e-5 K step accuracy)
// without over-solving intermediate BiCGSTAB systems when global Ekman upwelling contracts linearly.
[[nodiscard]] inline double computeEisenstatWalkerLinearTolerance(std::uint32_t iteration,
                                                                  double currentRightHandSideNorm,
                                                                  double previousRightHandSideNorm,
                                                                  double previousMaximumStepKelvin) noexcept {
    if (iteration + 1U >= lateralClimateMaximumNewtonIterations) {
        return lateralClimateNewtonLinearRelativeTolerance;
    }
    if (iteration == 0U) {
        return lateralClimateEisenstatWalkerMaximumTolerance;
    }
    double forcingTolerance = lateralClimateEisenstatWalkerMaximumTolerance;
    if (previousRightHandSideNorm > 0.0 && std::isfinite(currentRightHandSideNorm)) {
        const double ratio = currentRightHandSideNorm / previousRightHandSideNorm;
        forcingTolerance = std::min(forcingTolerance, 0.5 * ratio * ratio);
    }
    if (previousMaximumStepKelvin > 0.0 && std::isfinite(previousMaximumStepKelvin)) {
        const double stepTarget = (0.1 * lateralClimateNewtonStepToleranceKelvin) / previousMaximumStepKelvin;
        forcingTolerance = std::min(forcingTolerance, stepTarget);
    }
    return std::clamp(forcingTolerance, lateralClimateEisenstatWalkerMinimumTolerance,
                      lateralClimateEisenstatWalkerMaximumTolerance);
}

// Gathers exact skew-symmetric edge heat fluxes, zero-sum Ekman upwelling, and zero-sum cloud shortwave anomalies
// into per-cell lateral convergence and ocean basal heat flux (sum_i A_i F_lat[i] == 0 to < 1e-14).
inline void finalizeLateralClimateHeatFluxes(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                             const PlanetaryOceanCirculationField& oceanCirculationField,
                                             std::span<const double> atmosphericEdgeFluxWatts,
                                             std::span<const double> oceanEdgeFluxWatts,
                                             std::span<const double> upwellingHeatFlux,
                                             std::span<const double> cloudShortwaveFluxAnomalyWattsPerSquareMeter,
                                             std::size_t cellChunkSize, std::size_t cellChunkCount,
                                             LateralClimateThermalForcing& forcing, core::WorkQueue* activeWorkQueue) {
    const std::size_t cellCount = grid.totalCellCount;
    planetColumns::DeterministicChunkBuffer<double> chunkResidualPower(cellChunkCount, 0.0);
    double* residualPowerPointer = chunkResidualPower.data();
    const bool hasActiveOceanMask =
        oceanCirculationField.hasActiveOceanCirculation && oceanCirculationField.activeOceanMask.size() == cellCount;
    const bool hasCloudAnomaly = cloudShortwaveFluxAnomalyWattsPerSquareMeter.size() == cellCount;

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, activeWorkQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSignedPowerSum{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                double totalOutwardWatts = 0.0;
                double oceanOutwardWatts = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                    const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                    totalOutwardWatts += sign * (atmosphericEdgeFluxWatts[edgeIndex] + oceanEdgeFluxWatts[edgeIndex]);
                    oceanOutwardWatts += sign * oceanEdgeFluxWatts[edgeIndex];
                }
                const double cloudShortwaveAnomaly =
                    hasCloudAnomaly ? cloudShortwaveFluxAnomalyWattsPerSquareMeter[index] : 0.0;
                const double lateralHeatFlux =
                    -(totalOutwardWatts / area) + upwellingHeatFlux[index] + cloudShortwaveAnomaly;
                forcing.lateralHeatFluxWattsPerSquareMeter[index] = lateralHeatFlux;
                world::accumulate(localSignedPowerSum, area * lateralHeatFlux);

                if (hasActiveOceanMask && oceanCirculationField.activeOceanMask[index] != 0U) {
                    const double oceanHeatConvergence = -(oceanOutwardWatts / area) + upwellingHeatFlux[index];
                    forcing.oceanBasalHeatFluxWattsPerSquareMeter[index] =
                        computeOceanBasalHeatFluxWattsPerSquareMeter(oceanHeatConvergence);
                }
            }
            residualPowerPointer[chunkIndex] = world::combined(localSignedPowerSum);
        });
    forcing.edgeHeatFluxCheckResidualWatts = planetColumns::sumDeterministicChunkTotals(chunkResidualPower.span());
}

} // namespace derivean::simulation::columnClimate::detail
