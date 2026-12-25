#include "column-climate/fn/EvaluateLateralClimateHeatTransport.hpp"

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "column-climate/fn/EvaluateEnvironmentalLapseRate.hpp"
#include "column-climate/fn/LateralClimateColumnSetup.hpp"
#include "column-climate/fn/LateralClimateEdgeWeights.hpp"
#include "column-climate/fn/LateralClimateEkmanUpwelling.hpp"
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

    if (inputs.precomputedTerrestrialSnowCoverFraction.size() == cellCount) {
        forcing.terrestrialSnowCoverFraction.assign(inputs.precomputedTerrestrialSnowCoverFraction.begin(),
                                                    inputs.precomputedTerrestrialSnowCoverFraction.end());
    } else {
        static_cast<void>(evaluateTerrestrialSnowCoverAndMeanBareAlbedo(
            columns, inputs.latitudeInsolationFactors, inputs.atmosphereActive,
            inputs.totalSpatialSurfaceWaterMassKilograms, forcing.terrestrialSnowCoverFraction, workQueue));
    }

    core::WorkQueue* activeWorkQueue =
        (cellCount >= detail::sparseVoronoiParallelDispatchMinimumCells) ? workQueue : nullptr;
    const auto surfaceScan =
        detail::scanLateralClimateSurfaceState(columns, inputs.atmosphereActive, inputs.meanSurfaceTemperatureKelvin,
                                               inputs.totalSpatialSurfaceWaterMassKilograms, activeWorkQueue);
    const double specificHeatAir = computeAtmosphericMixtureSpecificHeatJoulesPerKilogramKelvin(columns.atmosphere);
    detail::LateralClimateColumnParameters columnParameters{};
    const std::span<const double> warmStartPotential =
        workspace != nullptr ? std::span<const double>(workspace->warmStartPotentialTemperatureKelvin)
                             : std::span<const double>{};
    detail::prepareLateralClimateColumnParameters(
        columns, surfaceScan, inputs, specificHeatAir, forcing.terrestrialSnowCoverFraction, warmStartPotential,
        forcing.localGreenhouseFactor, forcing.elevationLapseCoolingKelvin, columnParameters, activeWorkQueue);

    const auto dualTopology = acquireVoronoiDualEdgeTopology(grid);
    const auto edgeWeights = detail::prepareLateralClimateEdgeTransportWeights(
        columns, *dualTopology, surfaceWindField, oceanCirculationField, surfaceScan, hasAtmosphereTransport,
        specificHeatAir, activeWorkQueue);

    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    LateralClimateHeatTransportWorkspace localWorkspace{};
    LateralClimateHeatTransportWorkspace& activeWorkspace = workspace != nullptr ? *workspace : localWorkspace;
    activeWorkspace.newtonSystem.rows.resize(cellCount);
    activeWorkspace.newtonSystem.rightHandSide.assign(cellCount, 0.0);
    activeWorkspace.newtonStepKelvin.assign(cellCount, 0.0);
    activeWorkspace.atmosphericEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.oceanEdgeFluxWatts.assign(edgeCount, 0.0);
    activeWorkspace.upwellingHeatFlux.assign(cellCount, 0.0);
    activeWorkspace.upwellingDamping.assign(cellCount, 0.0);
    auto& newtonSystem = activeWorkspace.newtonSystem;
    auto& solverWorkspace = activeWorkspace.solverWorkspace;
    auto& newtonStepKelvin = activeWorkspace.newtonStepKelvin;
    auto& atmosphericEdgeFluxWatts = activeWorkspace.atmosphericEdgeFluxWatts;
    auto& oceanEdgeFluxWatts = activeWorkspace.oceanEdgeFluxWatts;
    auto& upwellingHeatFlux = activeWorkspace.upwellingHeatFlux;
    auto& upwellingDamping = activeWorkspace.upwellingDamping;
    planetColumns::DeterministicChunkBuffer<double> chunkPrimary(cellChunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<double> chunkSecondary(cellChunkCount, 0.0);

    constexpr double stefanBoltzmann = material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;
    constexpr double cosmicBackground = material::cosmicMicrowaveBackgroundTemperatureKelvin;
    constexpr double cosmicBackgroundFourth = cosmicBackground * cosmicBackground * cosmicBackground * cosmicBackground;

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
        planetColumns::dispatchDeterministicChunks(
            cellCount, cellChunkSize, activeWorkQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localRightHandSideSum{};
                world::CompensatedSum localConductanceSum{};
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

                    auto& row = newtonSystem.rows[index];
                    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[index];
                    row.neighborCount = neighborCount;
                    const double localConductance =
                        area * (radiativeDerivative + geothermalConductance + upwellingDamping[index]);
                    double diagonalSum = localConductance;
                    double netOutwardEdgeFluxWatts = 0.0;
                    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[index][slot];
                        const double sign = static_cast<double>(grid.cellIncidentEdgeSigns[index][slot]);
                        const auto& edge = grid.edges[edgeIndex];
                        const std::uint32_t neighborIndex =
                            (edge.firstCellIndex == index) ? edge.secondCellIndex : edge.firstCellIndex;
                        const double totalDiffusion = edgeWeights.atmosphericDiffusionWattsPerKelvin[edgeIndex] +
                                                      edgeWeights.oceanDiffusionWattsPerKelvin[edgeIndex];
                        const double outwardAtmosphericAdvection =
                            sign * edgeWeights.atmosphericAdvectionWattsPerKelvin[edgeIndex];
                        const double outwardOceanAdvection = sign * edgeWeights.oceanAdvectionWattsPerKelvin[edgeIndex];
                        diagonalSum += totalDiffusion + std::max(0.0, outwardAtmosphericAdvection) +
                                       std::max(0.0, outwardOceanAdvection);
                        row.neighborCellIndices[slot] = neighborIndex;
                        row.offDiagonalWeights[slot] = -totalDiffusion + std::min(0.0, outwardAtmosphericAdvection) +
                                                       std::min(0.0, outwardOceanAdvection);
                        netOutwardEdgeFluxWatts +=
                            sign * (atmosphericEdgeFluxWatts[edgeIndex] + oceanEdgeFluxWatts[edgeIndex]);
                    }
                    row.diagonalWeight = diagonalSum;
                    const double rightHandSide = -(
                        area *
                            (outgoingRadiation +
                             geothermalConductance * (temperature - columnParameters.crustTemperatureKelvin[index]) -
                             columnParameters.absorbedSolarFluxWattsPerSquareMeter[index] - upwellingHeatFlux[index]) +
                        netOutwardEdgeFluxWatts);
                    newtonSystem.rightHandSide[index] = rightHandSide;
                    world::accumulate(localRightHandSideSum, rightHandSide);
                    world::accumulate(localConductanceSum, localConductance);
                }
                chunkRightHandSideSum[chunkIndex] = world::combined(localRightHandSideSum);
                chunkConductanceSum[chunkIndex] = world::combined(localConductanceSum);
            });

        // Analytical Y_0^0 mean-mode shift eliminates the ill-conditioned near-nullspace constant mode on thick
        // high-pressure atmospheres (Venus / early steam) before BiCGSTAB iteration 1 without changing the solution.
        const double totalRightHandSide = planetColumns::sumDeterministicChunkTotals(chunkPrimary.span());
        const double totalConductance = planetColumns::sumDeterministicChunkTotals(chunkSecondary.span());
        const double uniformMeanStep = (totalConductance > 0.0 && std::isfinite(totalRightHandSide))
                                           ? (totalRightHandSide / totalConductance)
                                           : 0.0;
        std::fill(newtonStepKelvin.begin(), newtonStepKelvin.end(), uniformMeanStep);

        const SparseVoronoiSolveResult solveResult = solveSparseVoronoiLinearSystem(
            newtonSystem, newtonStepKelvin, solverWorkspace, true, activeWorkQueue,
            lateralClimateNewtonLinearRelativeTolerance, sparseVoronoiSolverDefaultMaximumIterations);
        if (!solveResult.converged) {
            return forcing;
        }

        const double maximumStep = detail::applyDampedClimateNewtonStep(
            cellCount, cellChunkSize, cellChunkCount, newtonStepKelvin, forcing.elevationLapseCoolingKelvin,
            columnParameters.potentialTemperatureKelvin, chunkPrimary, chunkSecondary, activeWorkQueue);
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

    planetColumns::DeterministicChunkBuffer<double> chunkResidualPower(cellChunkCount, 0.0);
    double* residualPowerPointer = chunkResidualPower.data();
    const bool hasActiveOceanMask =
        oceanCirculationField.hasActiveOceanCirculation && oceanCirculationField.activeOceanMask.size() == cellCount;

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
                const double lateralHeatFlux = -(totalOutwardWatts / area) + upwellingHeatFlux[index];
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
    return forcing;
}

} // namespace derivean::simulation::columnClimate
