// Cohesive sub-decadal quasi-static secular plate kinematics and committed-flux evaluator (300 lines).
#include "column-tectonics/fn/EvaluateSecularPlateKinematics.hpp"

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "column-tectonics/fn/RefreshSubcycleWaterLoadedElevation.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/fn/SynchronizeAdvectedEdgeDamage.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::columnTectonics::detail {

double computeCommittedPlateMaximumCellFluxRatePerSecond(
    const planetColumns::PlanetColumns& columns,
    const planetColumns::CompactColumnGridGeometry& compactGeometry) noexcept {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const auto* edgeMetricsPointer = compactGeometry.edgeMetrics.data();
    double maximumFluxRate = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const core::Vector3Double velocitySelf = core::addVectors(
            core::scaleVector(grid.cellEastTangents[cellIndex], columns.plateVelocityEastMetersPerSecond[cellIndex]),
            core::scaleVector(grid.cellNorthTangents[cellIndex], columns.plateVelocityNorthMetersPerSecond[cellIndex]));
        const double inverseArea = 1.0 / std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        double outflowAreaRate = 0.0;
        double inflowAreaRate = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const bool isFirst = (edge.firstCellIndex == cellIndex);
            const std::uint32_t neighborCell = isFirst ? edge.secondCellIndex : edge.firstCellIndex;
            const core::Vector3Double velocityNeighbor =
                core::addVectors(core::scaleVector(grid.cellEastTangents[neighborCell],
                                                   columns.plateVelocityEastMetersPerSecond[neighborCell]),
                                 core::scaleVector(grid.cellNorthTangents[neighborCell],
                                                   columns.plateVelocityNorthMetersPerSecond[neighborCell]));
            const double edgeNormalVelocity =
                0.5 * (core::computeDotProduct(velocitySelf,
                                               isFirst ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond) -
                       core::computeDotProduct(velocityNeighbor,
                                               isFirst ? edge.outwardTangentFromSecond : edge.outwardTangentFromFirst));
            const double fluxAreaRate = edgeNormalVelocity * edgeMetricsPointer[edgeIndex].edgeLengthMeters;
            if (fluxAreaRate > 0.0) {
                outflowAreaRate += fluxAreaRate;
            } else if (fluxAreaRate < 0.0) {
                inflowAreaRate += -fluxAreaRate;
            }
        }
        maximumFluxRate = std::max(maximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
    }
    return maximumFluxRate;
}

bool canUseQuasiStaticSecularPlateFlow(const planetColumns::PlanetColumns& columns, double durationSeconds) noexcept {
    if (!(durationSeconds > 0.0) || durationSeconds > quasiStaticSecularPlateVelocityThresholdSeconds) {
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
    output.edgeConvergenceMetersPerSecond.resize(edgeCount);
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

    // Share the exact rheology environment and static yield evaluation with SolvePlateVelocity so sub-decadal steps
    // enforce the same visco-plastic yield check across dt = 10 yr without unguarded sub-yield plastic damage.
    thread_local PlateVelocityWorkspace secularRheologyWorkspace{};
    secularRheologyWorkspace.cellSolidFraction.resize(cellCount);
    secularRheologyWorkspace.cellBrittleThickness.resize(cellCount);
    secularRheologyWorkspace.columnGravitationalPotentialEnergyStiffness.assign(cellCount, 0.0);

    const PlateRheologyEnvironment environment =
        computePlateRheologyEnvironment(columns, cellChunkSize, cellChunkCount, workQueue);
    double* solidFractionData = secularRheologyWorkspace.cellSolidFraction.data();
    double* brittleThicknessData = secularRheologyWorkspace.cellBrittleThickness.data();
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
                solidFractionData[cellIndex] =
                    1.0 - rheology::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[cellIndex]);
                brittleThicknessData[cellIndex] = columnFracture::computeBrittleLithosphereThicknessMeters(
                    columns.lithosphereThicknessMeters[cellIndex], columns.surfaceTemperatureKelvin[cellIndex],
                    columns.mantleTemperatureKelvin[cellIndex], columns.surfaceLiquidFraction[cellIndex]);
                const double eastSpeed = eastVelocityData[cellIndex];
                const double northSpeed = northVelocityData[cellIndex];
                plateVelocityVectorData[cellIndex] =
                    core::addVectors(core::scaleVector(grid.cellEastTangents[cellIndex], eastSpeed),
                                     core::scaleVector(grid.cellNorthTangents[cellIndex], northSpeed));
                localMaximumSpeed = std::max(localMaximumSpeed, std::hypot(eastSpeed, northSpeed));
            }
            chunkMaximumSpeed[chunkIndex] = localMaximumSpeed;
        });

    evaluateStaticPlateEdgeRheology(columns, environment.dryYieldStiffeningMultiplier,
                                    environment.meanMantleTemperatureKelvin, edgeChunkSize, secularRheologyWorkspace,
                                    workQueue);

    const auto strainRateGeometry = acquireStaticStrainRateGeometry(grid);
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    const auto* staticEdges = secularRheologyWorkspace.staticEdgeRheology.data();
    double* edgeYieldData = output.edgeYieldFraction.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                edgeYieldData[edgeIndex] =
                    std::clamp(staticEdges[edgeIndex].seedDamage, 0.0, columnFracture::maximumDamageValue);
            }
        });

    computeIntactWeightedCellVelocityGradientsPerSecond(
        grid, output.plateVelocity3dMetersPerSecond, output.edgeYieldFraction,
        secularRheologyWorkspace.intactCellVelocityGradientsPerSecond, workQueue, strainRateGeometry.get());

    const auto* edgeShearEntries = strainRateGeometry->edgeShearEntries.data();
    const auto* velocityGradientData = secularRheologyWorkspace.intactCellVelocityGradientsPerSecond.data();
    double* edgeNormalVelocityData = output.edgeNormalVelocityMetersPerSecond.data();
    double* edgeConvergenceData = output.edgeConvergenceMetersPerSecond.data();
    double* edgeStrainRateData = output.edgeTectonicStrainRatePerSecond.data();
    double* edgePlasticStrainRateData = output.edgePlasticStrainRatePerSecond.data();
    double* edgeEffectiveStressData = output.edgeEffectiveStressPascals.data();
    double* edgeRiftOpeningData = output.edgeRiftOpeningFactor.data();
    planetColumns::dispatchDeterministicChunks(
        edgeCount, edgeChunkSize, workQueue, [&](std::size_t, std::size_t beginEdge, std::size_t endEdge) noexcept {
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& shearEntry = edgeShearEntries[edgeIndex];
                const auto& staticEdge = staticEdges[edgeIndex];
                const PlateEdgeKinematics kinematics =
                    evaluatePlateEdgeKinematics(shearEntry, plateVelocityVectorData, velocityGradientData);
                const double strainRate = kinematics.strainRatePerSecond;
                edgeNormalVelocityData[edgeIndex] =
                    0.5 * (kinematics.velocityFromFirstMetersPerSecond - kinematics.velocityFromSecondMetersPerSecond);
                edgeConvergenceData[edgeIndex] = kinematics.edgeConvergenceMetersPerSecond;
                edgeStrainRateData[edgeIndex] = strainRate;

                double effectiveViscosity = staticEdge.damagedViscosityPascalSeconds;
                bool isActivelyYielding = false;
                if (staticEdge.solidYieldGate > 0.0 && staticEdge.meanBrittleThicknessMeters > 1.0 &&
                    strainRate > 1.0e-22) {
                    const double damagedTrialStressPascals =
                        staticEdge.damagedViscosityPascalSeconds * staticEdge.twoMeanSolid * strainRate;
                    if (damagedTrialStressPascals > staticEdge.yieldStressPascals) {
                        isActivelyYielding = true;
                        const double yieldedViscosity = std::clamp(
                            staticEdge.yieldStressPascals / (staticEdge.twoMeanSolid * strainRate),
                            staticEdge.faultFloorViscosityPascalSeconds, staticEdge.damagedViscosityPascalSeconds);
                        effectiveViscosity = (staticEdge.solidYieldGate >= 1.0)
                                                 ? yieldedViscosity
                                                 : std::clamp(std::exp(staticEdge.logDamagedViscosity +
                                                                       staticEdge.solidYieldGate *
                                                                           (std::log(std::max(yieldedViscosity, 1.0)) -
                                                                            staticEdge.logDamagedViscosity)),
                                                              staticEdge.faultFloorViscosityPascalSeconds,
                                                              staticEdge.damagedViscosityPascalSeconds);
                    }
                }
                const double actualStressPascals = effectiveViscosity * staticEdge.twoMeanSolid * strainRate;
                edgeEffectiveStressData[edgeIndex] = actualStressPascals;
                const double yieldedRatio = 1.0 - effectiveViscosity * staticEdge.inverseIntactViscosity;
                const double effectiveYield =
                    std::clamp(std::max(staticEdge.seedDamage, yieldedRatio), 0.0, columnFracture::maximumDamageValue);
                edgeYieldData[edgeIndex] = effectiveYield;

                double plasticStrainRate = 0.0;
                if (isActivelyYielding) {
                    const double onsetRamp = std::clamp((actualStressPascals - 0.85 * staticEdge.yieldStressPascals) /
                                                            std::max(0.15 * staticEdge.yieldStressPascals, 1.0),
                                                        0.0, 1.0);
                    const double plasticOnsetWeight = onsetRamp * onsetRamp * (3.0 - 2.0 * onsetRamp);
                    if (plasticOnsetWeight > 0.0) {
                        plasticStrainRate = staticEdge.solidYieldGate * plasticOnsetWeight * strainRate *
                                            std::max(0.0, 1.0 - effectiveViscosity * staticEdge.inverseIntactViscosity);
                    }
                }
                edgePlasticStrainRateData[edgeIndex] = plasticStrainRate;

                const double edgeDivergence = std::max(0.0, -kinematics.edgeConvergenceMetersPerSecond);
                const double divergenceRatio =
                    edgeDivergence / (edgeDivergence + activeCollisionVelocityScaleMetersPerSecond);
                edgeRiftOpeningData[edgeIndex] =
                    (edgeDivergence > 0.0 && effectiveYield > 0.1)
                        ? std::clamp((effectiveYield * effectiveYield) * divergenceRatio, 0.0, 1.0)
                        : 0.0;
            }
        });

    for (std::size_t chunkIndex = 0U; chunkIndex < cellChunkCount; ++chunkIndex) {
        output.maximumPlateSpeedMetersPerSecond =
            std::max(output.maximumPlateSpeedMetersPerSecond, chunkMaximumSpeed[chunkIndex]);
    }
    output.maximumCellFluxRatePerSecond = computeCommittedPlateMaximumCellFluxRatePerSecond(columns, *compactGeometry);
}

void executeQuasiStaticSecularTectonicsStep(planetColumns::PlanetColumns& columns, double durationSeconds,
                                            const planetColumns::CompactColumnGridGeometry& compactGeometry,
                                            std::size_t edgeChunkSize, std::size_t edgeChunkCount, bool refreshIsostasy,
                                            ColumnTectonicsStepScratch& scratch, ColumnTectonicsStepSummary& summary,
                                            core::WorkQueue* workQueue,
                                            ColumnSurfaceResurfacingOutput* surfaceResurfacingOut,
                                            double elapsedSeconds) {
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
    const double authoritativeWaterVolumeCubicMeters =
        refreshIsostasy ? computeAuthoritativeLiquidWaterVolumeCubicMeters(columns, workQueue) : 0.0;
    const double maximumLowerCrustDiffusionRatePerSecond =
        computeMaximumLowerCrustDiffusionRatePerSecond(columns, compactGeometry, workQueue, elapsedSeconds);
    const double advectionSubsteps =
        std::ceil((scratch.velocityOutput.maximumCellFluxRatePerSecond * durationSeconds) / crustalAdvectionCflNumber);
    const double diffusionSubsteps =
        std::min(std::ceil((maximumLowerCrustDiffusionRatePerSecond * durationSeconds) / lowerCrustDiffusionCflNumber),
                 static_cast<double>(maximumLowerCrustDiffusionSubsteps));
    const std::uint32_t substepCount = static_cast<std::uint32_t>(std::clamp(
        std::max(advectionSubsteps, diffusionSubsteps), 1.0, static_cast<double>(maximumCrustalAdvectionSubsteps)));
    summary.advectionSubsteps += substepCount;
    advectAndDifferentiateCrustalColumns(
        columns, scratch.velocityOutput.edgeNormalVelocityMetersPerSecond, durationSeconds, substepCount, summary,
        workQueue, scratch.velocityOutput.edgeRiftOpeningFactor, surfaceResurfacingOut, elapsedSeconds,
        scratch.velocityOutput.edgeConvergenceMetersPerSecond, scratch.velocityOutput.edgeYieldFraction);
    synchronizeAdvectedEdgeDamage(columns, compactGeometry, edgeChunkSize, edgeChunkCount, scratch, summary, workQueue);
    if (refreshIsostasy) {
        planetColumns::computeColumnIsostasy(columns, workQueue);
        if (authoritativeWaterVolumeCubicMeters > 0.0) {
            refreshSubcycleWaterLoadedElevation(columns, authoritativeWaterVolumeCubicMeters,
                                                scratch.subcycleDryElevationMeters, workQueue);
        }
    }
}

} // namespace derivean::simulation::columnTectonics::detail
