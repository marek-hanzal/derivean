#pragma once

#include "MantleDiffusionTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/ProjectMantleSpecificFieldBounds.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleLateralDiffusionLocalityFixtures(int& failureCount) {
    using namespace secularThermal;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(
        sphere::coarsePostImpactSubdivisionLevel, planetReferenceRadiusMeters);
    const std::size_t cellCount = grid->totalCellCount;
    const std::size_t edgeCount = grid->edges.size();
    MantleConvectionWorkspace workspace{};
    prepareMantleConvectionWorkspace(*grid, workspace);

    const double baseLengthUnit = 1.0 / workspace.maximumDiffusionGeometryFactorPerSquareMeter;
    const double totalColumnMass = mantleTotalMassKilograms / grid->totalSurfaceAreaSquareMeters;
    const double upperMass = upperMantleMassFraction * totalColumnMass;
    const double lowerMass = lowerMantleMassFraction * totalColumnMass;
    std::vector<double> variableUpperMasses(cellCount, upperMass);
    std::vector<double> northInitialUpper(cellCount, 0.0);
    std::vector<double> northInitialLower(cellCount, 0.0);
    std::vector<double> northInitialUpperRadiogenic(cellCount, 0.0);
    std::vector<double> northInitialLowerRadiogenic(cellCount, 0.0);
    std::vector<std::uint32_t> northCapCells{};
    std::vector<std::uint32_t> southCapCells{};
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        variableUpperMasses[cellIndex] = (1.0 + 0.15 * direction.coordinateZ) * upperMass;
        const double specific =
            direction.coordinateY > 0.0 ? (15.0 + 5.0 * direction.coordinateX) : (105.0 + 5.0 * direction.coordinateZ);
        northInitialUpper[cellIndex] = specific * variableUpperMasses[cellIndex];
        northInitialLower[cellIndex] = specific * lowerMass;
        northInitialUpperRadiogenic[cellIndex] = (1.0 + 0.4 * direction.coordinateX) * variableUpperMasses[cellIndex];
        northInitialLowerRadiogenic[cellIndex] = (1.0 + 0.4 * direction.coordinateZ) * lowerMass;
        if (direction.coordinateY > 0.35) {
            northCapCells.push_back(static_cast<std::uint32_t>(cellIndex));
        } else if (direction.coordinateY < -0.35) {
            southCapCells.push_back(static_cast<std::uint32_t>(cellIndex));
        }
    }
    const auto buildTwoCapEdges = [&](double northFourier, double southFourier) {
        std::vector<double> edges(edgeCount, 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const double firstCoordinateY =
                grid->cellDirections[workspace.compactEdges[edgeIndex].firstCellIndex].coordinateY;
            const double secondCoordinateY =
                grid->cellDirections[workspace.compactEdges[edgeIndex].secondCellIndex].coordinateY;
            if (firstCoordinateY > 0.35 && secondCoordinateY > 0.35) {
                edges[edgeIndex] = northFourier * baseLengthUnit;
            } else if (firstCoordinateY < -0.35 && secondCoordinateY < -0.35) {
                edges[edgeIndex] = southFourier * baseLengthUnit;
            }
        }
        return edges;
    };
    const auto integrateSubset = [&](std::span<const double> values, std::span<const std::uint32_t> subset) {
        double sum = 0.0;
        for (const std::uint32_t cellIndex : subset) {
            sum += values[cellIndex] * grid->cellAreasSquareMeters[cellIndex];
        }
        return sum;
    };

    // 1. Bit-exact remote-edge (Fo=0..1e15) and remote-mass invariance on both near-uniform AND variable masses.
    auto referenceUpper = northInitialUpper;
    auto referenceLower = northInitialLower;
    auto referenceUpperRadiogenic = northInitialUpperRadiogenic;
    auto referenceLowerRadiogenic = northInitialLowerRadiogenic;
    bool remoteInvarianceValid = applyConservativeMantleLateralDiffusion(
        *grid, buildTwoCapEdges(0.4, 0.0), variableUpperMasses, referenceUpper, referenceLower, workspace,
        referenceUpperRadiogenic, referenceLowerRadiogenic);
    for (const double remoteSouthFourier : {0.4, 8.0, 1.0e15}) {
        auto candidateUpper = northInitialUpper;
        auto candidateLower = northInitialLower;
        auto candidateUpperRadiogenic = northInitialUpperRadiogenic;
        auto candidateLowerRadiogenic = northInitialLowerRadiogenic;
        remoteInvarianceValid =
            remoteInvarianceValid &&
            applyConservativeMantleLateralDiffusion(*grid, buildTwoCapEdges(0.4, remoteSouthFourier),
                                                    variableUpperMasses, candidateUpper, candidateLower, workspace,
                                                    candidateUpperRadiogenic, candidateLowerRadiogenic);
        for (const std::uint32_t cellIndex : northCapCells) {
            if (candidateUpper[cellIndex] != referenceUpper[cellIndex] ||
                candidateLower[cellIndex] != referenceLower[cellIndex] ||
                candidateUpperRadiogenic[cellIndex] != referenceUpperRadiogenic[cellIndex] ||
                candidateLowerRadiogenic[cellIndex] != referenceLowerRadiogenic[cellIndex]) {
                remoteInvarianceValid = false;
            }
        }
    }
    auto perturbedVariableMasses = variableUpperMasses;
    perturbedVariableMasses[southCapCells[0U]] *= 3.14159;
    auto remoteVariableUpper = northInitialUpper;
    auto remoteVariableLower = northInitialLower;
    auto remoteVariableUpperRadiogenic = northInitialUpperRadiogenic;
    auto remoteVariableLowerRadiogenic = northInitialLowerRadiogenic;
    remoteInvarianceValid = remoteInvarianceValid && applyConservativeMantleLateralDiffusion(
                                                         *grid, buildTwoCapEdges(0.4, 0.0), perturbedVariableMasses,
                                                         remoteVariableUpper, remoteVariableLower, workspace,
                                                         remoteVariableUpperRadiogenic, remoteVariableLowerRadiogenic);
    for (const std::uint32_t cellIndex : northCapCells) {
        if (remoteVariableUpper[cellIndex] != referenceUpper[cellIndex] ||
            remoteVariableUpperRadiogenic[cellIndex] != referenceUpperRadiogenic[cellIndex]) {
            remoteInvarianceValid = false;
        }
    }
    std::vector<double> nearUniformMasses(cellCount, 1.0);
    nearUniformMasses[northCapCells[0U]] = 1.0 + 9.0e-13;
    auto nearUniformBaselineUpper = northInitialUpper;
    auto nearUniformBaselineLower = northInitialLower;
    auto nearUniformPerturbedUpper = northInitialUpper;
    auto nearUniformPerturbedLower = northInitialLower;
    remoteInvarianceValid = remoteInvarianceValid && applyConservativeMantleLateralDiffusion(
                                                         *grid, buildTwoCapEdges(0.4, 0.0), nearUniformMasses,
                                                         nearUniformBaselineUpper, nearUniformBaselineLower, workspace);
    nearUniformMasses[southCapCells[0U]] = 2.0;
    remoteInvarianceValid =
        remoteInvarianceValid &&
        applyConservativeMantleLateralDiffusion(*grid, buildTwoCapEdges(0.4, 0.0), nearUniformMasses,
                                                nearUniformPerturbedUpper, nearUniformPerturbedLower, workspace);
    for (const std::uint32_t cellIndex : northCapCells) {
        if (nearUniformPerturbedUpper[cellIndex] != nearUniformBaselineUpper[cellIndex]) {
            remoteInvarianceValid = false;
        }
    }
    requireSimulationCondition(
        failureCount, remoteInvarianceValid,
        "Connected-component per-component mass normalization preserves 0-ULP remote-edge and remote-mass locality "
        "on both near-uniform and variable-mass columns");

    // 2. Stiff Fo=1e6 PDE residual on all 4 fields, graph-size-bounded Fo=1e15 equilibrium collapse, and isolated
    //    low-contrast patch vs high-contrast quiescent exterior.
    const auto stiffNorthEdges = buildTwoCapEdges(1.0e6, 0.0);
    auto stiffUpper = northInitialUpper;
    auto stiffLower = northInitialLower;
    auto stiffUpperRadiogenic = northInitialUpperRadiogenic;
    auto stiffLowerRadiogenic = northInitialLowerRadiogenic;
    const bool stiffSolved =
        applyConservativeMantleLateralDiffusion(*grid, stiffNorthEdges, variableUpperMasses, stiffUpper, stiffLower,
                                                workspace, stiffUpperRadiogenic, stiffLowerRadiogenic);
    const double stiffUpperResidual = computeWrittenMantleDiffusionResidual(
        *grid, workspace, stiffNorthEdges, variableUpperMasses, northInitialUpper, stiffUpper, northCapCells);
    const double stiffLowerResidual = computeWrittenMantleDiffusionResidual(
        *grid, workspace, stiffNorthEdges, {}, northInitialLower, stiffLower, northCapCells);
    const double stiffUpperRadiogenicResidual =
        computeWrittenMantleDiffusionResidual(*grid, workspace, stiffNorthEdges, variableUpperMasses,
                                              northInitialUpperRadiogenic, stiffUpperRadiogenic, northCapCells);
    const double stiffLowerRadiogenicResidual = computeWrittenMantleDiffusionResidual(
        *grid, workspace, stiffNorthEdges, {}, northInitialLowerRadiogenic, stiffLowerRadiogenic, northCapCells);

    auto collapseUpper = northInitialUpper;
    auto collapseLower = northInitialLower;
    auto collapseUpperRadiogenic = northInitialUpperRadiogenic;
    auto collapseLowerRadiogenic = northInitialLowerRadiogenic;
    const bool collapseSolved = applyConservativeMantleLateralDiffusion(
        *grid, buildTwoCapEdges(1.0e15, 0.0), variableUpperMasses, collapseUpper, collapseLower, workspace,
        collapseUpperRadiogenic, collapseLowerRadiogenic);
    const double expectedNorthMean =
        integrateSubset(northInitialUpper, northCapCells) / integrateSubset(variableUpperMasses, northCapCells);
    const double expectedNorthRadiogenicMean = integrateSubset(northInitialUpperRadiogenic, northCapCells) /
                                               integrateSubset(variableUpperMasses, northCapCells);
    bool collapseAndQuiescentExact = collapseSolved;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid->cellDirections[cellIndex].coordinateY > 0.35) {
            if (std::abs(collapseUpper[cellIndex] / variableUpperMasses[cellIndex] - expectedNorthMean) > 1.0e-11 ||
                std::abs(collapseUpperRadiogenic[cellIndex] / variableUpperMasses[cellIndex] -
                         expectedNorthRadiogenicMean) > 1.0e-11) {
                collapseAndQuiescentExact = false;
            }
        } else if (collapseUpper[cellIndex] != northInitialUpper[cellIndex] ||
                   collapseUpperRadiogenic[cellIndex] != northInitialUpperRadiogenic[cellIndex] ||
                   stiffUpper[cellIndex] != northInitialUpper[cellIndex]) {
            collapseAndQuiescentExact = false;
        }
    }

    auto projectedColumns = northInitialUpper;
    const std::uint32_t northFirst = northCapCells[0U];
    const std::uint32_t northSecond = northCapCells[1U];
    const double shiftEnergy = 2.0 * variableUpperMasses[northFirst] * grid->cellAreasSquareMeters[northFirst];
    projectedColumns[northFirst] = 8.5 * variableUpperMasses[northFirst];
    projectedColumns[northSecond] += shiftEnergy / grid->cellAreasSquareMeters[northSecond];
    const double preProjectionNorthIntegral = integrateSubset(projectedColumns, northCapCells);
    projectMantleSpecificFieldOntoBounds(*grid, variableUpperMasses, 10.0, 20.0, projectedColumns, northCapCells);
    const double postProjectionNorthIntegral = integrateSubset(projectedColumns, northCapCells);
    bool projectionLocalAndBounded = std::abs(postProjectionNorthIntegral - preProjectionNorthIntegral) <=
                                     1.0e-13 * std::abs(preProjectionNorthIntegral);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid->cellDirections[cellIndex].coordinateY > 0.35) {
            const double specific = projectedColumns[cellIndex] / variableUpperMasses[cellIndex];
            if (specific < 10.0 - 1.0e-12 || specific > 20.0 + 1.0e-12) {
                projectionLocalAndBounded = false;
            }
        } else if (projectedColumns[cellIndex] != northInitialUpper[cellIndex]) {
            projectionLocalAndBounded = false;
        }
    }
    requireSimulationCondition(
        failureCount,
        stiffSolved && stiffUpperResidual < 1.0e-9 && stiffLowerResidual < 1.0e-9 &&
            stiffUpperRadiogenicResidual < 1.0e-9 && stiffLowerRadiogenicResidual < 1.0e-9 &&
            collapseAndQuiescentExact && projectionLocalAndBounded,
        "Stiff Fo=1e6 PDE residuals (<1e-9 across all 4 fields), capacity-weighted Poincare Fo=1e15 collapse, and "
        "component-local bound projection hold without cross-barrier leakage");
}

} // namespace derivean::simulation::test
