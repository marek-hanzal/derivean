#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/LateralClimateColumnSetup.hpp"
#include "column-climate/fn/LateralClimateEdgeWeights.hpp"
#include "column-climate/fn/LateralClimateEkmanUpwelling.hpp"
#include "column-climate/fn/LateralClimateNewtonHelpers.hpp"
#include "column-climate/fn/LateralClimateSurfaceScan.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/SparseVoronoiSolverPrimitives.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnClimate {

LateralClimateThermalForcing evaluateLateralClimateHeatTransport(
    const planetColumns::PlanetColumns& columns, const TwoDimensionalSurfaceWindField& surfaceWindField,
    const PlanetaryOceanCirculationField& oceanCirculationField, const LateralClimateHeatTransportInputs& inputs,
    core::WorkQueue* workQueue, LateralClimateHeatTransportWorkspace* workspace) {
    LateralClimateThermalForcing forcing{};
    if (!columns.grid || columns.columnCount() == 0U) {
        return forcing;
    }

    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t edgeCount = grid.edges.size();
    const double baseGreenhouse = inputs.atmosphereActive ? std::max(inputs.baseGreenhouseBlanketingFactor, 1.0) : 1.0;

    forcing.lateralHeatFluxWattsPerSquareMeter.assign(cellCount, 0.0);
    forcing.localGreenhouseFactor.assign(cellCount, baseGreenhouse);
    forcing.elevationLapseCoolingKelvin.assign(cellCount, 0.0);
    forcing.terrestrialSnowCoverFraction.assign(cellCount, 0.0);
    forcing.oceanBasalHeatFluxWattsPerSquareMeter.assign(
        cellCount, columnHydrosphere::temperatePolarOceanHeatFluxWattsPerSquareMeter);

    const bool hasAtmosphereTransport = inputs.atmosphereActive && (columns.atmosphere.surfacePressurePascals > 0.0);
    const bool hasOceanTransport = oceanCirculationField.hasActiveOceanCirculation;
    if (!hasAtmosphereTransport && !hasOceanTransport) {
        return forcing;
    }

    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    thread_local LateralClimateSurfaceScan scratchSurfaceScan{};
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
        detail::scanLateralClimateSurfaceStateInto(
            columns, inputs.atmosphereActive, inputs.meanSurfaceTemperatureKelvin,
            inputs.totalSpatialSurfaceWaterMassKilograms, scratchSurfaceScan, activeWorkQueue);
        surfaceScanPointer = &scratchSurfaceScan;
    }
    const LateralClimateSurfaceScan& surfaceScan = *surfaceScanPointer;

    const double specificHeatAir = computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(columns.atmosphere);
    thread_local detail::LateralClimateColumnParameters threadLocalColumnParameters{};
    auto& columnParameters = threadLocalColumnParameters;
    thread_local std::vector<double> scratchCommittedWarmStart{};
    std::span<const double> warmStartPotential{};
    static_cast<void>(detail::resolveWarmStartPotentialTemperature(columns, workspace, scratchCommittedWarmStart,
                                                                   warmStartPotential));
    detail::prepareLateralClimateColumnParameters(
        columns, surfaceScan, inputs, specificHeatAir, forcing.terrestrialSnowCoverFraction, warmStartPotential,
        forcing.localGreenhouseFactor, forcing.elevationLapseCoolingKelvin, columnParameters, activeWorkQueue);

    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    thread_local detail::LateralClimateEdgeTransportWeights edgeWeights{};
    detail::prepareLateralClimateEdgeTransportWeightsInto(columns, *dualTopology, surfaceWindField,
                                                          oceanCirculationField, surfaceScan, hasAtmosphereTransport,
                                                          specificHeatAir, edgeWeights, activeWorkQueue);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    thread_local LateralClimateHeatTransportWorkspace threadLocalWorkspace{};
    LateralClimateHeatTransportWorkspace& activeWorkspace = workspace != nullptr ? *workspace : threadLocalWorkspace;
    activeWorkspace.newtonSystem.rightHandSide.assign(cellCount, 0.0);
    activeWorkspace.newtonStepKelvin.assign(cellCount, 0.0);
    activeWorkspace.atmosphericEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.oceanEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.upwellingHeatFlux.assign(cellCount, 0.0);
    activeWorkspace.upwellingDamping.assign(cellCount, 0.0);
    auto& newtonSystem = activeWorkspace.newtonSystem;
    auto& baseTransportDiagonal = activeWorkspace.baseTransportDiagonal;
    auto& solverWorkspace = activeWorkspace.solverWorkspace;
    auto& newtonStepKelvin = activeWorkspace.newtonStepKelvin;
    auto& atmosphericEdgeFluxWatts = activeWorkspace.atmosphericEdgeFluxWatts;
    auto& oceanEdgeFluxWatts = activeWorkspace.oceanEdgeFluxWatts;
    auto& upwellingHeatFlux = activeWorkspace.upwellingHeatFlux;
    auto& upwellingDamping = activeWorkspace.upwellingDamping;

    detail::assembleInvariantLateralHeatMatrixRows(grid, edgeWeights, newtonSystem, baseTransportDiagonal,
                                                   cellChunkSize, activeWorkQueue);

    planetColumns::DeterministicChunkBuffer<double> chunkPrimary(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSecondary(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkRightHandSideNormSquared(cellChunkCount, 0.0);
    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    constexpr double cosmicBackgroundFourth = cosmicBackground * cosmicBackground * cosmicBackground * cosmicBackground;

    double previousRightHandSideNorm = 0.0;
    double previousMaximumStepKelvin = 0.0;
    bool hasMultigridHierarchy = false;
    for (std::uint32_t iteration = 0U; iteration < lateralClimateMaximumNewtonIterations; ++iteration) {
        detail::evaluateZeroSumEkmanUpwellingHeatFlux(
            grid, oceanCirculationField, columnParameters.potentialTemperatureKelvin,
            forcing.elevationLapseCoolingKelvin, columns.parameters.uniformInsolationControl, upwellingHeatFlux,
            upwellingDamping, activeWorkQueue);
        detail::populateAllEdgeHeatFluxes(grid, edgeWeights, columnParameters.potentialTemperatureKelvin,
                                          forcing.elevationLapseCoolingKelvin, atmosphericEdgeFluxWatts,
                                          oceanEdgeFluxWatts, activeWorkQueue);

        double* chunkRightHandSideSum = chunkPrimary.data();
        double* chunkConductanceSum = chunkSecondary.data();
        double* chunkNormSquaredSum = chunkRightHandSideNormSquared.data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localRightHandSideSum{};
                world::CompensatedSum localConductanceSum{};
                world::CompensatedSum localNormSquaredSum{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                    const double temperature =
                        std::max(cosmicBackground, columnParameters.potentialTemperatureKelvin[index] -
                                                       forcing.elevationLapseCoolingKelvin[index]);
                    const double temperatureCubed = temperature * temperature * temperature;
                    const double effectiveEmissivity = columnParameters.effectiveRadiativeEmissivity[index];
                    const double outgoingRadiation = effectiveEmissivity * stefanBoltzmann *
                                                     (temperatureCubed * temperature - cosmicBackgroundFourth);
                    const double radiativeDerivative = 4.0 * effectiveEmissivity * stefanBoltzmann * temperatureCubed;
                    const double geothermalConductance =
                        columnParameters.geothermalConductanceWattsPerSquareMeterKelvin[index];

                    const double localConductance =
                        area * (radiativeDerivative + geothermalConductance + upwellingDamping[index]);
                    newtonSystem.rows[index].diagonalWeight = localConductance + baseTransportDiagonal[index];

                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                    double netOutwardEdgeFluxWatts = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                        netOutwardEdgeFluxWatts +=
                            sign * (atmosphericEdgeFluxWatts[edgeIndex] + oceanEdgeFluxWatts[edgeIndex]);
                    }
                    const double rightHandSide = -(
                        area *
                            (outgoingRadiation +
                             geothermalConductance * (temperature - columnParameters.crustTemperatureKelvin[index]) -
                             columnParameters.absorbedSolarFluxWattsPerSquareMeter[index] - upwellingHeatFlux[index]) +
                        netOutwardEdgeFluxWatts);
                    newtonSystem.rightHandSide[index] = rightHandSide;
                    world::accumulate(localRightHandSideSum, rightHandSide);
                    world::accumulate(localConductanceSum, localConductance);
                    world::accumulate(localNormSquaredSum, rightHandSide * rightHandSide);
                }
                chunkRightHandSideSum[chunkIndex] = world::combined(localRightHandSideSum);
                chunkConductanceSum[chunkIndex] = world::combined(localConductanceSum);
                chunkNormSquaredSum[chunkIndex] = world::combined(localNormSquaredSum);
            });

        const double totalRightHandSide = planetColumns::sumDeterministicChunkTotals(chunkPrimary.span());
        const double totalConductance = planetColumns::sumDeterministicChunkTotals(chunkSecondary.span());
        const double currentRightHandSideNorm =
            std::sqrt(std::max(planetColumns::sumDeterministicChunkTotals(chunkRightHandSideNormSquared.span()), 0.0));
        const double uniformMeanStep = (totalConductance > 0.0 && std::isfinite(totalRightHandSide))
                                           ? (totalRightHandSide / totalConductance)
                                           : 0.0;
        std::fill(newtonStepKelvin.begin(), newtonStepKelvin.end(), uniformMeanStep);
        if (iteration == 0U) {
            hasMultigridHierarchy = buildSparseVoronoiMultigridHierarchy(
                newtonSystem, grid.subdivisionLevel, activeWorkspace.multigridHierarchy, 1.0, baseTransportDiagonal);
        } else if (hasMultigridHierarchy) {
            refreshSparseVoronoiMultigridDiagonals(newtonSystem, baseTransportDiagonal,
                                                   activeWorkspace.multigridHierarchy);
        }

        const double linearTolerance = detail::computeEisenstatWalkerLinearTolerance(
            iteration, currentRightHandSideNorm, previousRightHandSideNorm, previousMaximumStepKelvin);
        const SparseVoronoiSolveResult solveResult =
            solveSparseVoronoiLinearSystem(newtonSystem, newtonStepKelvin, solverWorkspace, true, activeWorkQueue,
                                           linearTolerance, sparseVoronoiSolverDefaultMaximumIterations,
                                           hasMultigridHierarchy ? &activeWorkspace.multigridHierarchy : nullptr);
        if (!solveResult.converged) {
            return forcing;
        }

        const double maximumStep = detail::applyDampedClimateNewtonStep(
            cellCount, cellChunkSize, cellChunkCount, newtonStepKelvin, forcing.elevationLapseCoolingKelvin,
            columnParameters.potentialTemperatureKelvin, chunkPrimary, chunkSecondary, activeWorkQueue);
        previousRightHandSideNorm = currentRightHandSideNorm;
        previousMaximumStepKelvin = maximumStep;
        if (maximumStep <= lateralClimateNewtonStepToleranceKelvin) {
            break;
        }
    }

    if (workspace != nullptr) {
        workspace->warmStartPotentialTemperatureKelvin = columnParameters.potentialTemperatureKelvin;
    }

    detail::evaluateZeroSumEkmanUpwellingHeatFlux(
        grid, oceanCirculationField, columnParameters.potentialTemperatureKelvin, forcing.elevationLapseCoolingKelvin,
        columns.parameters.uniformInsolationControl, upwellingHeatFlux, upwellingDamping, activeWorkQueue);
    detail::populateAllEdgeHeatFluxes(grid, edgeWeights, columnParameters.potentialTemperatureKelvin,
                                      forcing.elevationLapseCoolingKelvin, atmosphericEdgeFluxWatts, oceanEdgeFluxWatts,
                                      activeWorkQueue);
    detail::finalizeLateralClimateHeatFluxes(grid, oceanCirculationField, atmosphericEdgeFluxWatts, oceanEdgeFluxWatts,
                                             upwellingHeatFlux,
                                             columnParameters.cloudShortwaveFluxAnomalyWattsPerSquareMeter,
                                             cellChunkSize, cellChunkCount, forcing, activeWorkQueue);
    return forcing;
}

} // namespace derivean::simulation::columnClimate
