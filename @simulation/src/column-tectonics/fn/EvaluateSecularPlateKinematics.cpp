#include "column-tectonics/fn/EvaluateSecularPlateKinematics.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "column-tectonics/fn/SynchronizeAdvectedEdgeDamage.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnTectonics::detail {

bool canUseQuasiStaticSecularPlateFlow(const planetColumns::PlanetColumns& columns, double durationSeconds,
                                       bool forcePlateVelocitySolve) noexcept {
    if (forcePlateVelocitySolve || !(durationSeconds > 0.0) ||
        durationSeconds > quasiStaticSecularPlateVelocityThresholdSeconds) {
        return false;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return false;
    }
    bool hasCommittedPlateVelocity = false;
    std::uint32_t moltenColumnCount = 0U;
    const std::uint32_t moltenThresholdCount = (cellCount + 99U) / 100U;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (columns.plateVelocityEastMetersPerSecond[cellIndex] != 0.0 ||
            columns.plateVelocityNorthMetersPerSecond[cellIndex] != 0.0) {
            hasCommittedPlateVelocity = true;
        }
        if (columns.surfaceLiquidFraction[cellIndex] > planetColumns::crustMeltPercolationThreshold) {
            ++moltenColumnCount;
            if (moltenColumnCount >= moltenThresholdCount) {
                return false;
            }
        }
    }
    return hasCommittedPlateVelocity;
}

void evaluateCommittedSecularPlateKinematics(const planetColumns::PlanetColumns& columns,
                                             PlateVelocitySolveOutput& output, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(edgeCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    output.plateVelocity3dMetersPerSecond.resize(cellCount);
    output.edgeNormalVelocityMetersPerSecond.resize(edgeCount);
    output.edgeTectonicStrainRatePerSecond.resize(edgeCount);
    output.edgePlasticStrainRatePerSecond.resize(edgeCount);
    output.edgeYieldFraction.resize(edgeCount);
    output.edgeRiftOpeningFactor.resize(edgeCount);
    output.edgeEffectiveStressPascals.assign(edgeCount, 0.0);
    output.solverIterations = 0U;
    output.finalLinearRelativeResidual = 0.0;
    output.finalMaximumLogViscosityChange = 0.0;
    output.maximumTensileStressPascals = 0.0;
    output.maximumPlateSpeedMetersPerSecond = 0.0;
    output.maximumCellFluxRatePerSecond = 0.0;

    core::Vector3Double* plateVelocityVectorData = output.plateVelocity3dMetersPerSecond.data();
    const double* eastVelocityData = columns.plateVelocityEastMetersPerSecond.data();
    const double* northVelocityData = columns.plateVelocityNorthMetersPerSecond.data();
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumSpeedBuffer(cellChunkCount, 0.0);
    double* chunkMaximumSpeed = chunkMaximumSpeedBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumSpeed = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double eastSpeed = eastVelocityData[cellIndex];
                const double northSpeed = northVelocityData[cellIndex];
                plateVelocityVectorData[cellIndex] =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex], eastSpeed),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex], northSpeed));
                localMaximumSpeed = std::max(localMaximumSpeed, std::hypot(eastSpeed, northSpeed));
            }
            chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
        });

    const auto strainRateGeometry = acquireStaticStrainRateGeometry(grid);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* edgeEndpoints = compactGeometry->edgeEndpoints.data();
    const double* brittleDamageData = columns.brittleDamage.data();
    const double* liquidFractionData = columns.surfaceLiquidFraction.data();
    double* edgeYieldData = output.edgeYieldFraction.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto endpoints = edgeEndpoints[edgeIndex];
                edgeYieldData[edgeIndex] =
                    std::clamp(planetColumns::evaluatePairEdgeDamage(brittleDamageData[endpoints.firstCellIndex],
                                                                     brittleDamageData[endpoints.secondCellIndex]),
                               0.0, columnFracture::maximumDamageValue);
            }
        });

    std::vector<double> intactCellVorticityPerSecond;
    computeIntactWeightedCellVorticityPerSecond(grid, output.plateVelocity3dMetersPerSecond, output.edgeYieldFraction,
                                                intactCellVorticityPerSecond, workQueue, strainRateGeometry.get());

    const auto* edgeShearEntries = strainRateGeometry->edgeShearEntries.data();
    const double* vorticityData = intactCellVorticityPerSecond.data();
    double* edgeNormalVelocityData = output.edgeNormalVelocityMetersPerSecond.data();
    double* edgeStrainRateData = output.edgeTectonicStrainRatePerSecond.data();
    double* edgePlasticStrainRateData = output.edgePlasticStrainRatePerSecond.data();
    double* edgeRiftOpeningData = output.edgeRiftOpeningFactor.data();

    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& shearEntry = edgeShearEntries[edgeIndex];
                const PlateEdgeKinematics kinematics =
                    evaluatePlateEdgeKinematics(shearEntry, plateVelocityVectorData, vorticityData);
                edgeNormalVelocityData[edgeIndex] =
                    0.5 * (kinematics.velocityFromFirstMetersPerSecond - kinematics.velocityFromSecondMetersPerSecond);
                edgeStrainRateData[edgeIndex] = kinematics.strainRatePerSecond;

                const double solidFirst =
                    1.0 - rheology::smoothMeltMobilityFactor(liquidFractionData[shearEntry.firstCellIndex]);
                const double solidSecond =
                    1.0 - rheology::smoothMeltMobilityFactor(liquidFractionData[shearEntry.secondCellIndex]);
                const double solidYieldGate = computeSolidYieldGate(0.5 * (solidFirst + solidSecond));
                const double boundaryWeakness = edgeYieldData[edgeIndex];
                edgePlasticStrainRateData[edgeIndex] =
                    solidYieldGate * boundaryWeakness * kinematics.strainRatePerSecond;

                const double edgeDivergence = std::max(0.0, -kinematics.edgeConvergenceMetersPerSecond);
                if (edgeDivergence > 0.0 && boundaryWeakness > 0.1) {
                    const double divergenceRatio =
                        edgeDivergence / (edgeDivergence + activeCollisionVelocityScaleMetersPerSecond);
                    edgeRiftOpeningData[edgeIndex] =
                        std::clamp((boundaryWeakness * boundaryWeakness) * divergenceRatio, 0.0, 1.0);
                } else {
                    edgeRiftOpeningData[edgeIndex] = 0.0;
                }
            }
        });

    const auto* edgeMetricsPointer = compactGeometry->edgeMetrics.data();
    planetColumns::DeterministicChunkBuffer<double> chunkMaximumFluxBuffer(cellChunkCount, 0.0);
    double* chunkMaximumFlux = chunkMaximumFluxBuffer.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            double localMaximumFluxRate = 0.0;
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                double outflowAreaRate = 0.0;
                double inflowAreaRate = 0.0;
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    const double signedVelocity = static_cast<double>(grid.cellIncidentEdgeSigns[cellIndex][slot]) *
                                                  edgeNormalVelocityData[edgeIndex];
                    const double fluxAreaRate = signedVelocity * edgeMetricsPointer[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            chunkMaximumFlux[chunkIndex] = localMaximumFluxRate;
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, chunkMaximumSpeed[chunkIndex]);
        output.maximumCellFluxRatePerSecond =
            std::max(output.maximumCellFluxRatePerSecond, chunkMaximumFlux[chunkIndex]);
    }
}

void executeQuasiStaticSecularTectonicsStep(planetColumns::PlanetColumns& columns, double durationSeconds,
                                            const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                            std::size_t edgeChunkSize, std::size_t edgeChunkCount, bool refreshIsostasy,
                                            ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                            core::WorkQueue* workQueue,
                                            ColumnSurfaceResurfacingOutput* surfaceResurfacingOut) {
    const std::uint32_t cellCount = columns.columnCount();
    summary.maximumSlabPullLoadKilogramsPerSquareMeter = recomputeColumnSlabPullBuoyancyLoads(columns, workQueue);
    evaluateCommittedSecularPlateKinematics(columns, scratch.velocityOutput, workQueue);
    summary.maximumPlateSpeedMetersPerSecond = scratch.velocityOutput.maximumPlateSpeedMetersPerSecond;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        summary.maximumStrainRatePerSecond =
            std::max(summary.maximumStrainRatePerSecond, columns.strainRatePerSecond[cellIndex]);
    }
    scratch.previousBrittleDamage = columns.brittleDamage;
    updateAdvectedPlateDamage(columns, scratch.velocityOutput.edgePlasticStrainRatePerSecond, durationSeconds,
                              workQueue);
    const double rawSubsteps =
        std::ceil((scratch.velocityOutput.maximumCellFluxRatePerSecond * durationSeconds) / crustalAdvectionCflNumber);
    const std::uint32_t substepCount =
        static_cast<std::uint32_t>(std::clamp(rawSubsteps, 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
    summary.advectionSubsteps += substepCount;
    advectAndDifferentiateCrustalColumns(columns, scratch.velocityOutput.edgeNormalVelocityMetersPerSecond,
                                         durationSeconds, substepCount, summary, workQueue,
                                         scratch.velocityOutput.edgeRiftOpeningFactor, surfaceResurfacingOut);
    synchronizeAdvectedEdgeDamage(columns, compactGeometry, edgeChunkSize, edgeChunkCount, scratch, summary, workQueue);
    if (refreshIsostasy) {
        planetColumns::computeColumnIsostasy(columns, workQueue);
    }
}

} // namespace derivean::simulation::columnTectonics::detail
