// Cohesive parallel plate-boundary kinematics & damage maintenance owner (~280 lines): evaluates edge convergence and
// 2D tangent strain-rate invariants, exact per-cell CFL flux bounds, viscous-dissipation damage maintenance vs.
// cratonic suturing ODE, and crack-tip visco-plastic nucleation with 1T == NT bitwise parity.
#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <utility>
#include <vector>

namespace derivean::simulation::columnTectonics {

struct TectonicKinematicsAndDamageOutput {
    std::vector<double> edgeNormalVelocityMetersPerSecond;
    std::vector<double> edgeTectonicStrainRatePerSecond;
    double maximumCellFluxRatePerSecond = 0.0;
};

// Parallel bitwise-deterministic (1T == NT) edge kinematics, exact per-cell CFL inflow/outflow rates, simultaneous
// thermal annealing + Bercovici & Ricard (2012, 2014) viscous-dissipation maintenance + cold cratonic suturing ODE,
// and time-scaled 1D crack-tip visco-plastic nucleation (Tackley 2000; Mallard et al. 2016; Lenardic et al. 2003).
[[nodiscard]] inline TectonicKinematicsAndDamageOutput updatePlateBoundaryKinematicsAndDamage(
    planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
    double durationSeconds, core::WorkQueue* workQueue = nullptr) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();
    const std::size_t cellChunkCount =
        planetColumns::computeDeterministicChunkCount(cellCount, planetColumns::deterministicColumnChunkSize);
    const std::size_t edgeChunkCount =
        planetColumns::computeDeterministicChunkCount(edgeCount, planetColumns::deterministicEdgeChunkSize);

    std::vector<double> chunkWeightedMantle(cellChunkCount, 0.0);
    std::vector<double> chunkSolidAngle(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localMantle{};
            world::CompensatedSum localSolidAngle{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localMantle, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
                world::accumulate(localSolidAngle, solidAngle);
            }
            chunkWeightedMantle[chunkIndex] = world::combined(localMantle);
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
        });
    const double totalSolidAngle = std::max(planetColumns::sumDeterministicChunkTotals(chunkSolidAngle), 1.0e-12);
    const double meanMantleTemperature =
        planetColumns::sumDeterministicChunkTotals(chunkWeightedMantle) / totalSolidAngle;

    std::vector<double> cellStrainRateSecondInvariant;
    computeCellStrainRateSecondInvariant(grid, plateVelocity3dMetersPerSecond, cellStrainRateSecondInvariant,
                                         workQueue);

    TectonicKinematicsAndDamageOutput output{};
    output.edgeNormalVelocityMetersPerSecond.assign(edgeCount, 0.0);
    output.edgeTectonicStrainRatePerSecond.assign(edgeCount, 0.0);

    std::vector<double> edgeNucleationDrivingScore(edgeCount, 0.0);
    std::vector<std::vector<std::pair<double, std::size_t>>> chunkNucleationCandidates(edgeChunkCount);
    constexpr double activeCollisionVelocityScale = 0.005 / chronology::secondsPerJulianYear;

    planetColumns::dispatchDeterministicChunks(
        edgeCount, planetColumns::deterministicEdgeChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginEdge, std::size_t endEdge) noexcept {
            auto& localCandidates = chunkNucleationCandidates[chunkIndex];
            for (std::size_t edgeIndex = beginEdge; edgeIndex < endEdge; ++edgeIndex) {
                const auto& edge = grid.edges[edgeIndex];
                const std::uint32_t firstCell = edge.firstCellIndex;
                const std::uint32_t secondCell = edge.secondCellIndex;

                const double velocityFromFirst =
                    core::computeDotProduct(plateVelocity3dMetersPerSecond[firstCell], edge.outwardTangentFromFirst);
                const double velocityFromSecond =
                    core::computeDotProduct(plateVelocity3dMetersPerSecond[secondCell], edge.outwardTangentFromSecond);
                const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
                output.edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

                const double edgeConvergence = velocityFromFirst + velocityFromSecond;
                const double normalStrainRate = std::abs(edgeConvergence) / std::max(edge.centerDistanceMeters, 1.0);
                const double isotropicTensorStrainRate =
                    std::min(cellStrainRateSecondInvariant[firstCell], cellStrainRateSecondInvariant[secondCell]);
                const double strainRate = std::max(normalStrainRate, isotropicTensorStrainRate);
                output.edgeTectonicStrainRatePerSecond[edgeIndex] = strainRate;

                const double interiorKeel = std::min(columns.cratonicKeelThicknessMeters[firstCell],
                                                     columns.cratonicKeelThicknessMeters[secondCell]);
                const double edgeMantleTemperature =
                    0.5 * (columns.mantleTemperatureKelvin[firstCell] + columns.mantleTemperatureKelvin[secondCell]);
                const double plumeExcessKelvin = std::max(0.0, edgeMantleTemperature - meanMantleTemperature);
                const double plumeRatio = plumeExcessKelvin / cratonicPlumeThermalWeakeningScaleKelvin;
                const double cratonKeelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
                const double coldCratonInterior =
                    (cratonKeelFraction * cratonKeelFraction) / (1.0 + plumeRatio * plumeRatio);

                const double meanSolid =
                    1.0 - 0.5 * (columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[firstCell]) +
                                 columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[secondCell]));
                const double edgeBrittleThickness =
                    0.5 *
                    (columnFracture::computeBrittleLithosphereThicknessMeters(
                         columns.lithosphereThicknessMeters[firstCell], columns.surfaceTemperatureKelvin[firstCell],
                         columns.mantleTemperatureKelvin[firstCell], columns.surfaceLiquidFraction[firstCell]) +
                     columnFracture::computeBrittleLithosphereThicknessMeters(
                         columns.lithosphereThicknessMeters[secondCell], columns.surfaceTemperatureKelvin[secondCell],
                         columns.mantleTemperatureKelvin[secondCell], columns.surfaceLiquidFraction[secondCell]));

                const double meanOverburdenPascals = 0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                                     columns.parameters.surfaceGravityMetersPerSecondSquared *
                                                     edgeBrittleThickness;
                const double cratonYieldMultiplier = 1.0 + 2.0 * coldCratonInterior;
                const double overburdenYieldPascals =
                    tectonicEffectiveYieldSaturationPascals *
                    (meanOverburdenPascals / (meanOverburdenPascals + tectonicEffectiveYieldOverburdenScalePascals));
                const double tectonicYieldPascals = (tectonicEffectiveYieldCohesionPascals + overburdenYieldPascals) *
                                                    cratonYieldMultiplier * columns.edgeStrengthFactor[edgeIndex];
                const double intactTectonicStressPascals =
                    2.0 * intactLithosphereViscosityPascalSeconds * meanSolid * strainRate;

                double updatedDamage = columns.edgeDamage[edgeIndex];
                if (updatedDamage > 0.0) {
                    const double shearZoneRootTemperature =
                        std::min(edgeMantleTemperature, columnFracture::brittleDuctileTransitionTemperatureKelvin +
                                                            0.15 * std::max(0.0, edgeMantleTemperature - 1550.0));
                    const double thermalHealSeconds =
                        columnFracture::computeDamageHealingTimescaleSeconds(shearZoneRootTemperature, updatedDamage);
                    const double thermalHealRate = 1.0 / std::max(thermalHealSeconds, 1.0);

                    const double intactBeforeUpdate = std::clamp(1.0 - updatedDamage, 0.0, 1.0);
                    const double edgeFaultRatio = computeEdgeFaultViscosityRatio(edge.centerDistanceMeters);
                    const double faultViscosityRatio =
                        intactBeforeUpdate * intactBeforeUpdate * (1.0 - edgeFaultRatio) + edgeFaultRatio;
                    const double stressToYieldRatio =
                        tectonicYieldPascals > 1.0 ? (intactTectonicStressPascals / tectonicYieldPascals) : 0.0;
                    const double dissipationRatio = faultViscosityRatio * stressToYieldRatio * stressToYieldRatio;

                    const double convergenceRatio = std::max(0.0, edgeConvergence) / activeCollisionVelocityScale;
                    const double cratonInactiveWeight =
                        1.0 / ((1.0 + dissipationRatio) * (1.0 + convergenceRatio * convergenceRatio));
                    const double cratonSutureRate =
                        (coldCratonInterior * cratonInactiveWeight) / (2.0 * cratonicSutureHealingTimescaleSeconds);

                    const double totalHealRate = thermalHealRate + cratonSutureRate;
                    const double driveRate =
                        ((1.0 - coldCratonInterior * cratonInactiveWeight) * dissipationRatio * updatedDamage) /
                        activeBoundaryDamageMaintenanceTimescaleSeconds;
                    const double totalRate = driveRate + totalHealRate;
                    if (totalRate > 0.0) {
                        const double equilibriumDamage = (driveRate / totalRate) * columnFracture::maximumDamageValue;
                        updatedDamage = equilibriumDamage +
                                        (updatedDamage - equilibriumDamage) * std::exp(-totalRate * durationSeconds);
                    }
                }

                const double intactFraction = std::clamp(1.0 - updatedDamage, 0.0, 1.0);
                if (intactFraction > 1.0e-3 && meanSolid > 0.25 && edgeBrittleThickness > 1.0 && strainRate > 0.0 &&
                    intactTectonicStressPascals > tectonicYieldPascals && tectonicYieldPascals > 1.0) {
                    const double stressRatio = intactTectonicStressPascals / tectonicYieldPascals;
                    const double variationalDrive = intactFraction * stressRatio * stressRatio;
                    if (variationalDrive > 1.0 + 1.0e-4) {
                        edgeNucleationDrivingScore[edgeIndex] = variationalDrive;
                        localCandidates.emplace_back(stressRatio, edgeIndex);
                    }
                }
                columns.edgeDamage[edgeIndex] = std::clamp(updatedDamage, 0.0, columnFracture::maximumDamageValue);
            }
        });

    // Cell-gather exact per-cell CFL outflow and inflow rates in fixed incident-edge slot order.
    std::vector<double> chunkMaximumFluxRate(cellChunkCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, planetColumns::deterministicColumnChunkSize, workQueue,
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
                                                  output.edgeNormalVelocityMetersPerSecond[edgeIndex];
                    const double fluxAreaRate = signedVelocity * grid.edges[edgeIndex].edgeLengthMeters;
                    if (fluxAreaRate > 0.0) {
                        outflowAreaRate += fluxAreaRate;
                    } else if (fluxAreaRate < 0.0) {
                        inflowAreaRate += -fluxAreaRate;
                    }
                }
                localMaximumFluxRate =
                    std::max(localMaximumFluxRate, std::max(outflowAreaRate, inflowAreaRate) * inverseArea);
            }
            chunkMaximumFluxRate[chunkIndex] = localMaximumFluxRate;
        });
    for (const double value : chunkMaximumFluxRate) {
        output.maximumCellFluxRatePerSecond = std::max(output.maximumCellFluxRatePerSecond, value);
    }

    std::vector<std::pair<double, std::size_t>> nucleationCandidates;
    for (const auto& localCandidates : chunkNucleationCandidates) {
        nucleationCandidates.insert(nucleationCandidates.end(), localCandidates.begin(), localCandidates.end());
    }
    if (!nucleationCandidates.empty()) {
        const double timeScaleFactor =
            std::clamp(durationSeconds / (5.0e6 * chronology::secondsPerJulianYear), 0.25, 2.0);
        const std::size_t maximumNucleations = std::max<std::size_t>(
            1U,
            static_cast<std::size_t>(std::ceil(0.15 * std::sqrt(static_cast<double>(edgeCount)) * timeScaleFactor)));
        std::ranges::sort(nucleationCandidates, [&](const auto& left, const auto& right) noexcept {
            const double leftScore = edgeNucleationDrivingScore[left.second];
            const double rightScore = edgeNucleationDrivingScore[right.second];
            if (leftScore != rightScore) {
                return leftScore > rightScore;
            }
            return left.second < right.second;
        });
        const auto isLocalStressPeak = [&](std::size_t candidateEdge, double candidateScore) noexcept {
            const auto& edge = grid.edges[candidateEdge];
            const std::array<std::uint32_t, 2U> endpoints{edge.firstCellIndex, edge.secondCellIndex};
            for (const std::uint32_t cellIndex : endpoints) {
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::size_t adjacentEdge = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    if (adjacentEdge == candidateEdge) {
                        continue;
                    }
                    if (edgeNucleationDrivingScore[adjacentEdge] > candidateScore + 1.0e-12) {
                        return false;
                    }
                }
            }
            return true;
        };
        std::size_t appliedNucleations = 0U;
        for (const auto& [stressRatio, edgeIndex] : nucleationCandidates) {
            if (appliedNucleations >= maximumNucleations) {
                break;
            }
            if (!isLocalStressPeak(edgeIndex, edgeNucleationDrivingScore[edgeIndex])) {
                continue;
            }
            const double overstress = stressRatio - 1.0;
            const double equilibriumDamage =
                std::clamp(1.0 - 1.0 / (stressRatio * stressRatio), 0.0, columnFracture::maximumDamageValue);
            const double nucleation =
                1.0 - std::exp(-(overstress * durationSeconds) / tectonicDamageNucleationTimescaleSeconds);
            const double currentDamage = columns.edgeDamage[edgeIndex];
            const double targetDamage = std::max(currentDamage, equilibriumDamage);
            columns.edgeDamage[edgeIndex] = std::clamp(currentDamage + (targetDamage - currentDamage) * nucleation, 0.0,
                                                       columnFracture::maximumDamageValue);
            ++appliedNucleations;
        }
    }

    return output;
}

} // namespace derivean::simulation::columnTectonics
