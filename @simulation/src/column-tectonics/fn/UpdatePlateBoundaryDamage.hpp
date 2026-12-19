#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "vector/schema/Vector3Double.hpp"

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
    double maximumCellOutflowRatePerSecond = 0.0;
};

// Evaluates edge-normal velocities, exact per-cell CFL outflow rates, active plate-boundary damage maintenance, cold
// cratonic interior suturing, and locally non-maximum-suppressed 1D crack-tip visco-plastic nucleation
// (Bercovici & Ricard 2012, 2014; Tackley 2000; Mallard et al. 2016; Lenardic, Moresi & Muhlhaus 2003).
[[nodiscard]] inline TectonicKinematicsAndDamageOutput updatePlateBoundaryKinematicsAndDamage(
    planetColumns::PlanetColumns& columns, std::span<const core::Vector3Double> plateVelocity3dMetersPerSecond,
    double durationSeconds) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t edgeCount = columns.edgeCount();

    world::CompensatedSum weightedMantleSum{};
    world::CompensatedSum solidAngleSum{};
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
        world::accumulate(weightedMantleSum, solidAngle * columns.mantleTemperatureKelvin[cellIndex]);
        world::accumulate(solidAngleSum, solidAngle);
    }
    const double totalSolidAngle = std::max(world::combined(solidAngleSum), 1.0e-12);
    const double meanMantleTemperature = world::combined(weightedMantleSum) / totalSolidAngle;

    TectonicKinematicsAndDamageOutput output{};
    output.edgeNormalVelocityMetersPerSecond.assign(edgeCount, 0.0);
    output.edgeTectonicStrainRatePerSecond.assign(edgeCount, 0.0);

    std::vector<double> cellOutflowRatePerSecond(cellCount, 0.0);
    std::vector<double> edgeNucleationStressRatio(edgeCount, 0.0);
    std::vector<std::pair<double, std::size_t>> nucleationCandidates;
    nucleationCandidates.reserve(edgeCount / 16U);

    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t firstCell = edge.firstCellIndex;
        const std::uint32_t secondCell = edge.secondCellIndex;

        const double velocityFromFirst =
            core::computeDotProduct(plateVelocity3dMetersPerSecond[firstCell], edge.outwardTangentFromFirst);
        const double velocityFromSecond =
            core::computeDotProduct(plateVelocity3dMetersPerSecond[secondCell], edge.outwardTangentFromSecond);
        const double normalVelocity = 0.5 * (velocityFromFirst - velocityFromSecond);
        output.edgeNormalVelocityMetersPerSecond[edgeIndex] = normalVelocity;

        const double convergenceSpeed = std::abs(velocityFromFirst + velocityFromSecond);
        const double strainRate = convergenceSpeed / std::max(edge.centerDistanceMeters, 1.0);
        output.edgeTectonicStrainRatePerSecond[edgeIndex] = strainRate;

        const double interiorKeel =
            std::min(columns.cratonicKeelThicknessMeters[firstCell], columns.cratonicKeelThicknessMeters[secondCell]);
        const double edgeMantleTemp =
            0.5 * (columns.mantleTemperatureKelvin[firstCell] + columns.mantleTemperatureKelvin[secondCell]);
        const double plumeExcessKelvin = std::max(0.0, edgeMantleTemp - meanMantleTemperature);
        const double plumeRatio = plumeExcessKelvin / cratonicPlumeThermalWeakeningScaleKelvin;
        const double cratonKeelFraction = interiorKeel / (interiorKeel + cratonicSutureKeelScaleMeters);
        const double coldCratonInterior = (cratonKeelFraction * cratonKeelFraction) / (1.0 + plumeRatio * plumeRatio);

        const double meanSolid =
            1.0 - 0.5 * (columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[firstCell]) +
                         columnThermal::smoothMeltMobilityFactor(columns.surfaceLiquidFraction[secondCell]));
        const double edgeBrittleThickness =
            0.5 * (columnFracture::computeBrittleLithosphereThicknessMeters(
                       columns.lithosphereThicknessMeters[firstCell], columns.surfaceTemperatureKelvin[firstCell],
                       columns.mantleTemperatureKelvin[firstCell], columns.surfaceLiquidFraction[firstCell]) +
                   columnFracture::computeBrittleLithosphereThicknessMeters(
                       columns.lithosphereThicknessMeters[secondCell], columns.surfaceTemperatureKelvin[secondCell],
                       columns.mantleTemperatureKelvin[secondCell], columns.surfaceLiquidFraction[secondCell]));

        double updatedDamage = columns.edgeDamage[edgeIndex];
        if (updatedDamage > 0.0) {
            const double normalizedRate = strainRate / activeBoundaryDamageReferenceStrainRatePerSecond;
            const double normalizedRateSquared = normalizedRate * normalizedRate;

            const double cratonRiftRatio = strainRate / cratonicSutureReferenceStrainRatePerSecond;
            const double cratonInactiveWeight = 1.0 / (1.0 + cratonRiftRatio * cratonRiftRatio);
            const double cratonSutureRatePerSecond =
                coldCratonInterior * cratonInactiveWeight *
                ((1.0 / cratonicSutureHealingTimescaleSeconds) +
                 (std::abs(normalVelocity) / std::max(edge.centerDistanceMeters, 1.0)));

            const double annealedDamage = updatedDamage * std::exp(-cratonSutureRatePerSecond * durationSeconds);
            const double effectiveDrive =
                (1.0 - coldCratonInterior * cratonInactiveWeight) * normalizedRateSquared * annealedDamage;
            const double regeneration =
                1.0 - std::exp(-(effectiveDrive * durationSeconds) / activeBoundaryDamageMaintenanceTimescaleSeconds);
            updatedDamage = annealedDamage + (columnFracture::maximumDamageValue - annealedDamage) * regeneration;
        }

        if (updatedDamage < 0.85 && meanSolid > 0.25 && edgeBrittleThickness > 1.0 && strainRate > 0.0) {
            const double intactTectonicStressPascals =
                1.5 * intactLithosphereViscosityPascalSeconds * meanSolid * strainRate;
            const double meanOverburdenPascals = 0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
                                                 columns.parameters.surfaceGravityMetersPerSecondSquared *
                                                 edgeBrittleThickness;
            const double cratonYieldMultiplier = 1.0 + 2.0 * coldCratonInterior;
            const double overburdenYieldPascals =
                tectonicEffectiveYieldSaturationPascals *
                (meanOverburdenPascals / (meanOverburdenPascals + tectonicEffectiveYieldOverburdenScalePascals));
            const double tectonicYieldPascals = (tectonicEffectiveYieldCohesionPascals + overburdenYieldPascals) *
                                                cratonYieldMultiplier * columns.edgeStrengthFactor[edgeIndex];
            if (intactTectonicStressPascals > tectonicYieldPascals && tectonicYieldPascals > 1.0) {
                const double stressRatio = intactTectonicStressPascals / tectonicYieldPascals;
                edgeNucleationStressRatio[edgeIndex] = stressRatio;
                nucleationCandidates.emplace_back(stressRatio, edgeIndex);
            }
        }
        columns.edgeDamage[edgeIndex] = std::clamp(updatedDamage, 0.0, columnFracture::maximumDamageValue);

        // Exact multi-dimensional per-cell outgoing flux rate sum_{out} |v_e| L_e / A_U (replaces 3.5x
        // over-conservative 6 * max_edge bound, cutting advection substeps & numerical diffusion simultaneously).
        if (std::abs(normalVelocity) > 0.0) {
            const std::uint32_t upwindCell = normalVelocity >= 0.0 ? firstCell : secondCell;
            cellOutflowRatePerSecond[upwindCell] += (std::abs(normalVelocity) * edge.edgeLengthMeters) /
                                                    std::max(grid.cellAreasSquareMeters[upwindCell], 1.0);
        }
    }

    for (const double cellOutflow : cellOutflowRatePerSecond) {
        output.maximumCellOutflowRatePerSecond = std::max(output.maximumCellOutflowRatePerSecond, cellOutflow);
    }

    if (!nucleationCandidates.empty()) {
        const std::size_t maximumNucleationsPerStep = std::max<std::size_t>(
            1U, static_cast<std::size_t>(std::ceil(0.20 * std::sqrt(static_cast<double>(edgeCount)))));
        std::ranges::sort(nucleationCandidates, [](const auto& left, const auto& right) noexcept {
            if (left.first != right.first) {
                return left.first > right.first;
            }
            return left.second < right.second;
        });
        const auto isLocalStressPeak = [&](std::size_t candidateEdge, double candidateRatio) noexcept {
            const auto& edge = grid.edges[candidateEdge];
            const std::array<std::uint32_t, 2U> endpoints{edge.firstCellIndex, edge.secondCellIndex};
            for (const std::uint32_t cellIndex : endpoints) {
                const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
                for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
                    const std::size_t adjacentEdge = grid.cellIncidentEdgeIndices[cellIndex][slot];
                    if (adjacentEdge == candidateEdge) {
                        continue;
                    }
                    if (edgeNucleationStressRatio[adjacentEdge] > candidateRatio + 1.0e-12) {
                        return false;
                    }
                }
            }
            return true;
        };
        std::size_t appliedNucleations = 0U;
        for (const auto& [stressRatio, edgeIndex] : nucleationCandidates) {
            if (appliedNucleations >= maximumNucleationsPerStep) {
                break;
            }
            if (!isLocalStressPeak(edgeIndex, stressRatio)) {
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
