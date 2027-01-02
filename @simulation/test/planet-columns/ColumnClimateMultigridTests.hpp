// Cohesive non-symmetric spherical Voronoi multigrid solver verification header (312 lines): L4/L5 convergence,
// diagonal-only Newton refresh parity, 1T == 4T determinism, pure-Neumann singularity fallback, and grid-size guards.
#pragma once

#include "SimulationTestSupport.hpp"

#include "column-climate/fn/ApplySparseVoronoiMultigridCycle.hpp"
#include "column-climate/fn/BuildSparseVoronoiMultigrid.hpp"
#include "column-climate/fn/SolveSparseVoronoiLinearSystem.hpp"
#include "column-climate/fn/VoronoiDualEdgeTopology.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test::columnClimateMultigridDetail {

using namespace columnClimate;

inline void buildMaskedAdvectionDiffusionSystem(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                const VoronoiDualEdgeTopology& topology, double smoothingLengthMeters,
                                                double advectionScale, double localMassScale,
                                                SparseVoronoiLinearSystem& systemOut,
                                                std::vector<double>& baseTransportDiagonalOut,
                                                std::vector<double>& exactSolutionOut,
                                                std::vector<std::uint8_t>& activeMaskOut) {
    const std::uint32_t cellCount = grid.totalCellCount;
    const double lengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    systemOut.assignIdentity(cellCount);
    baseTransportDiagonalOut.assign(cellCount, 0.0);
    exactSolutionOut.assign(cellCount, 0.0);
    activeMaskOut.assign(cellCount, 0U);

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const bool isActive = direction.coordinateX < 0.25;
        activeMaskOut[cellIndex] = isActive ? 1U : 0U;
        if (isActive) {
            const double boundaryFade = 0.25 - direction.coordinateX;
            exactSolutionOut[cellIndex] =
                boundaryFade * (1.8 * direction.coordinateY + 0.9 * direction.coordinateZ + 0.6);
        }
    }

    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (activeMaskOut[cellIndex] == 0U) {
            systemOut.clearInactiveRow(cellIndex);
            continue;
        }
        const double localMass = localMassScale * grid.cellAreasSquareMeters[cellIndex] *
                                 (1.0 + 0.4 * std::abs(grid.cellDirections[cellIndex].coordinateY));
        const std::uint8_t polygonNeighbors = grid.cellPolygonVertexCounts[cellIndex];
        std::uint8_t activeSlot = 0U;
        double transportDiagonal = 0.0;
        for (std::uint8_t slot = 0U; slot < polygonNeighbors; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const std::int8_t incidentSign = grid.cellIncidentEdgeSigns[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const auto& dualEdge = topology.edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double diffusion = lengthSquared * dualEdge.edgeLengthOverCenterDistance;
            const double advection =
                static_cast<double>(incidentSign) * advectionScale * dualEdge.deltaSineLatitudeStartMinusEnd;
            transportDiagonal += diffusion + std::max(advection, 0.0);
            if (activeMaskOut[neighborIndex] != 0U) {
                auto& row = systemOut.offDiagonalRows[cellIndex];
                row.neighborCellIndices[activeSlot] = neighborIndex;
                row.offDiagonalWeights[activeSlot] = -diffusion + std::min(advection, 0.0);
                ++activeSlot;
            }
        }
        systemOut.neighborCounts[cellIndex] = activeSlot;
        systemOut.padUnusedNeighborSlots(cellIndex, activeSlot);
        const double diagonalWeight = localMass + transportDiagonal;
        systemOut.diagonalWeights[cellIndex] = diagonalWeight;
        baseTransportDiagonalOut[cellIndex] = transportDiagonal;
        double rightHandSide = diagonalWeight * exactSolutionOut[cellIndex];
        const auto& row = systemOut.offDiagonalRows[cellIndex];
        for (std::uint8_t slot = 0U; slot < activeSlot; ++slot) {
            rightHandSide += row.offDiagonalWeights[slot] * exactSolutionOut[row.neighborCellIndices[slot]];
        }
        systemOut.rightHandSide[cellIndex] = rightHandSide;
    }
}

[[nodiscard]] inline double computeMaximumRelativeError(const std::vector<double>& computedSolution,
                                                        const std::vector<double>& exactSolution) noexcept {
    double maximumAbsoluteError = 0.0;
    double maximumReferenceMagnitude = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < exactSolution.size(); ++cellIndex) {
        maximumAbsoluteError =
            std::max(maximumAbsoluteError, std::abs(computedSolution[cellIndex] - exactSolution[cellIndex]));
        maximumReferenceMagnitude = std::max(maximumReferenceMagnitude, std::abs(exactSolution[cellIndex]));
    }
    return maximumAbsoluteError / std::max(maximumReferenceMagnitude, 1.0e-12);
}

inline void verifyColumnClimateMultigrid(int& failures) {
    constexpr double earthRadiusMeters = 6.371e6;
    constexpr double smoothingLengthMeters = 1.6e6;
    const double advectionScale = 0.45 * smoothingLengthMeters * smoothingLengthMeters / earthRadiusMeters;

    // 1. L4 masked non-symmetric advection-diffusion: multigrid vs Jacobi convergence, exact zero on inactive cells,
    //    and exact parity between fast diagonal-only Newton refresh and full hierarchy rebuild.
    const auto gridLevelFour = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(4U, earthRadiusMeters);
    const auto topologyLevelFour = acquireVoronoiDualEdgeTopology(gridLevelFour);
    SparseVoronoiLinearSystem maskedSystemFour{};
    std::vector<double> baseTransportDiagonalFour;
    std::vector<double> exactSolutionFour;
    std::vector<std::uint8_t> activeMaskFour;
    buildMaskedAdvectionDiffusionSystem(gridLevelFour, *topologyLevelFour, smoothingLengthMeters, advectionScale, 0.15,
                                        maskedSystemFour, baseTransportDiagonalFour, exactSolutionFour, activeMaskFour);

    SparseVoronoiMultigridHierarchy hierarchyFour{};
    const bool builtLevelFour =
        buildSparseVoronoiMultigridHierarchy(maskedSystemFour, 4U, hierarchyFour, 1.0, baseTransportDiagonalFour);

    std::vector<double> solutionJacobiFour;
    std::vector<double> solutionMultigridFour;
    const auto jacobiResultFour =
        solveSparseVoronoiLinearSystem(maskedSystemFour, solutionJacobiFour, false, nullptr, 1.0e-12, 600U, nullptr);
    const auto multigridResultFour = solveSparseVoronoiLinearSystem(maskedSystemFour, solutionMultigridFour, false,
                                                                    nullptr, 1.0e-12, 200U, &hierarchyFour);
    const double multigridErrorFour = computeMaximumRelativeError(solutionMultigridFour, exactSolutionFour);
    bool inactiveCellsExactZeroFour = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < gridLevelFour.totalCellCount; ++cellIndex) {
        if (activeMaskFour[cellIndex] == 0U && solutionMultigridFour[cellIndex] != 0.0) {
            inactiveCellsExactZeroFour = false;
        }
    }

    // Mutate only the local mass diagonal (like an EBM Newton step) and verify fast refresh matches full rebuild.
    SparseVoronoiLinearSystem mutatedSystemFour{};
    std::vector<double> mutatedBaseDiagonalFour;
    std::vector<double> mutatedExactFour;
    std::vector<std::uint8_t> mutatedMaskFour;
    buildMaskedAdvectionDiffusionSystem(gridLevelFour, *topologyLevelFour, smoothingLengthMeters, advectionScale, 0.65,
                                        mutatedSystemFour, mutatedBaseDiagonalFour, mutatedExactFour, mutatedMaskFour);
    refreshSparseVoronoiMultigridDiagonals(mutatedSystemFour, mutatedBaseDiagonalFour, hierarchyFour);

    SparseVoronoiMultigridHierarchy rebuiltHierarchyFour{};
    const bool rebuiltLevelFour =
        buildSparseVoronoiMultigridHierarchy(mutatedSystemFour, 4U, rebuiltHierarchyFour, 1.0, mutatedBaseDiagonalFour);
    double maximumCoarseDiagonalMismatch = 0.0;
    for (std::size_t levelIndex = 0U; levelIndex < hierarchyFour.coarseLevels.size(); ++levelIndex) {
        const auto& refreshedLevel = hierarchyFour.coarseLevels[levelIndex];
        const auto& rebuiltLevel = rebuiltHierarchyFour.coarseLevels[levelIndex];
        for (std::uint32_t coarseIndex = 0U; coarseIndex < refreshedLevel.cellCount; ++coarseIndex) {
            const double difference =
                std::abs(refreshedLevel.diagonalWeights[coarseIndex] - rebuiltLevel.diagonalWeights[coarseIndex]);
            const double scale = std::max(std::abs(rebuiltLevel.diagonalWeights[coarseIndex]), 1.0e-12);
            maximumCoarseDiagonalMismatch = std::max(maximumCoarseDiagonalMismatch, difference / scale);
        }
    }
    std::vector<double> refreshedSolutionFour;
    const auto refreshedResultFour = solveSparseVoronoiLinearSystem(mutatedSystemFour, refreshedSolutionFour, false,
                                                                    nullptr, 1.0e-12, 200U, &hierarchyFour);
    const double refreshedErrorFour = computeMaximumRelativeError(refreshedSolutionFour, mutatedExactFour);

    // 2. L5 (>= 4096 cells) parallel deterministic chunk-local Gauss-Seidel 1T == 4T bitwise parity.
    const auto gridLevelFive = world::voronoiSphere::buildVoronoiSphereGridForSubdivisionLevel(5U, earthRadiusMeters);
    const auto topologyLevelFive = acquireVoronoiDualEdgeTopology(gridLevelFive);
    SparseVoronoiLinearSystem maskedSystemFive{};
    std::vector<double> baseTransportDiagonalFive;
    std::vector<double> exactSolutionFive;
    std::vector<std::uint8_t> activeMaskFive;
    buildMaskedAdvectionDiffusionSystem(gridLevelFive, *topologyLevelFive, smoothingLengthMeters, advectionScale, 0.12,
                                        maskedSystemFive, baseTransportDiagonalFive, exactSolutionFive, activeMaskFive);

    SparseVoronoiMultigridHierarchy hierarchyFiveSingle{};
    SparseVoronoiMultigridHierarchy hierarchyFiveMulti{};
    const bool builtLevelFive = buildSparseVoronoiMultigridHierarchy(maskedSystemFive, 5U, hierarchyFiveSingle, 1.0) &&
                                buildSparseVoronoiMultigridHierarchy(maskedSystemFive, 5U, hierarchyFiveMulti, 1.0);
    core::WorkQueue workQueue(4U);
    std::vector<double> solutionFiveSingle;
    std::vector<double> solutionFiveMulti;
    const auto resultFiveSingle = solveSparseVoronoiLinearSystem(maskedSystemFive, solutionFiveSingle, false, nullptr,
                                                                 1.0e-11, 200U, &hierarchyFiveSingle);
    const auto resultFiveMulti = solveSparseVoronoiLinearSystem(maskedSystemFive, solutionFiveMulti, false, &workQueue,
                                                                1.0e-11, 200U, &hierarchyFiveMulti);
    const double errorFive = computeMaximumRelativeError(solutionFiveSingle, exactSolutionFive);
    const bool bitwiseParityFive =
        (solutionFiveSingle == solutionFiveMulti) && (resultFiveSingle.iterations == resultFiveMulti.iterations);

    // 3. Degenerate all-inactive and zero-mass pure-Neumann fallback safety (finite output, no NaN/crash).
    SparseVoronoiLinearSystem allInactiveSystem{};
    allInactiveSystem.assignIdentity(gridLevelFour.totalCellCount);
    SparseVoronoiMultigridHierarchy inactiveHierarchy{};
    const bool builtInactive = buildSparseVoronoiMultigridHierarchy(allInactiveSystem, 4U, inactiveHierarchy, 1.0);
    std::vector<double> inactiveSolution(gridLevelFour.totalCellCount, 3.0);
    const auto inactiveResult = solveSparseVoronoiLinearSystem(allInactiveSystem, inactiveSolution, true, nullptr,
                                                               1.0e-10, 50U, &inactiveHierarchy);
    bool inactiveAllZero = inactiveResult.converged && inactiveResult.iterations == 0U;
    for (double value : inactiveSolution) {
        inactiveAllZero &= (value == 0.0);
    }

    // Exact zero-pivot coarsest level triggers the damped Gauss-Seidel fallback cleanly with finite output.
    SparseVoronoiLinearSystem singularSystem{};
    singularSystem.assignIdentity(gridLevelFour.totalCellCount);
    singularSystem.rightHandSide.assign(gridLevelFour.totalCellCount, 1.0);
    std::vector<double> singularInverseDiagonal(gridLevelFour.totalCellCount, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < gridLevelFour.totalCellCount; ++cellIndex) {
        singularSystem.neighborCounts[cellIndex] = 1U;
        singularSystem.offDiagonalRows[cellIndex].neighborCellIndices[0U] =
            (cellIndex + 1U) % gridLevelFour.totalCellCount;
        singularSystem.offDiagonalRows[cellIndex].offDiagonalWeights[0U] = 0.0;
        singularSystem.diagonalWeights[cellIndex] = 0.0;
    }
    SparseVoronoiMultigridHierarchy singularHierarchy{};
    const bool builtSingular = buildSparseVoronoiMultigridHierarchy(singularSystem, 4U, singularHierarchy, 1.0);
    std::vector<double> singularPreconditioned(gridLevelFour.totalCellCount, 0.0);
    applySparseVoronoiMultigridCycle(singularSystem, singularHierarchy, singularInverseDiagonal,
                                     singularSystem.rightHandSide, singularPreconditioned, 256U, nullptr);
    bool singularFallbackClean = builtSingular && !singularHierarchy.coarsestFactorization.valid;
    for (double value : singularPreconditioned) {
        singularFallbackClean &= std::isfinite(value);
    }

    // 4. Pure-Neumann zero-mass L4 singularity (constant null-mode on full closed S^2): the 1e-12 relative pivot floor
    //    rejects the rank-deficient roundoff pivot at L1 cleanly, falling back to finite damped Gauss-Seidel/Jacobi,
    //    and a mismatched L4 hierarchy passed to an L5 system falls back cleanly to Jacobi without crashing.
    SparseVoronoiLinearSystem neumannSystem{};
    neumannSystem.assignIdentity(gridLevelFour.totalCellCount);
    std::vector<double> neumannExact(gridLevelFour.totalCellCount, 0.0);
    double neumannMean = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < gridLevelFour.totalCellCount; ++cellIndex) {
        const auto& direction = gridLevelFour.cellDirections[cellIndex];
        neumannExact[cellIndex] =
            1.5 * direction.coordinateY - 0.7 * direction.coordinateX + 0.4 * direction.coordinateZ;
        neumannMean += neumannExact[cellIndex];
    }
    neumannMean /= static_cast<double>(gridLevelFour.totalCellCount);
    for (double& value : neumannExact) {
        value -= neumannMean;
    }
    const double neumannLengthSquared = smoothingLengthMeters * smoothingLengthMeters;
    for (std::uint32_t cellIndex = 0U; cellIndex < gridLevelFour.totalCellCount; ++cellIndex) {
        const std::uint8_t neighborCount = gridLevelFour.cellPolygonVertexCounts[cellIndex];
        double diagonal = 0.0;
        auto& row = neumannSystem.offDiagonalRows[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = gridLevelFour.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = gridLevelFour.edges[edgeIndex];
            const auto& dualEdge = topologyLevelFour->edges[edgeIndex];
            const std::uint32_t neighborIndex =
                (edge.firstCellIndex == cellIndex) ? edge.secondCellIndex : edge.firstCellIndex;
            const double diffusion = neumannLengthSquared * dualEdge.edgeLengthOverCenterDistance;
            diagonal += diffusion;
            row.neighborCellIndices[slot] = neighborIndex;
            row.offDiagonalWeights[slot] = -diffusion;
        }
        neumannSystem.neighborCounts[cellIndex] = neighborCount;
        neumannSystem.padUnusedNeighborSlots(cellIndex, neighborCount);
        neumannSystem.diagonalWeights[cellIndex] = diagonal;
        double rightHandSide = diagonal * neumannExact[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            rightHandSide += row.offDiagonalWeights[slot] * neumannExact[row.neighborCellIndices[slot]];
        }
        neumannSystem.rightHandSide[cellIndex] = rightHandSide;
    }
    SparseVoronoiMultigridHierarchy neumannHierarchy{};
    const bool builtNeumann = buildSparseVoronoiMultigridHierarchy(neumannSystem, 4U, neumannHierarchy, 1.0);
    std::vector<double> neumannSolution;
    const auto neumannResult =
        solveSparseVoronoiLinearSystem(neumannSystem, neumannSolution, false, nullptr, 1.0e-7, 250U, &neumannHierarchy);
    bool neumannFallbackClean = builtNeumann && !neumannHierarchy.coarsestFactorization.valid &&
                                std::isfinite(neumannResult.relativeResidual) &&
                                neumannResult.relativeResidual < 1.0e-6;
    for (double value : neumannSolution) {
        neumannFallbackClean &= std::isfinite(value);
    }

    // Mismatched L4 hierarchy passed to L5 solve must gracefully ignore MG and solve via Jacobi without crash.
    std::vector<double> mismatchedHierarchySolution;
    const auto mismatchedHierarchyResult = solveSparseVoronoiLinearSystem(maskedSystemFive, mismatchedHierarchySolution,
                                                                          false, nullptr, 1.0e-8, 600U, &hierarchyFour);
    const double mismatchedHierarchyError = computeMaximumRelativeError(mismatchedHierarchySolution, exactSolutionFive);

    if (currentTest.verbose) {
        std::printf("  [columnClimate-multigrid] L4 jacobiIters=%u mgIters=%u err=%.3e refreshMismatch=%.3e "
                    "refreshIters=%u L5 mgIters=%u err=%.3e parity1T4T=%s singularLuValid=%s "
                    "neumannLuValid=%s neumannRelRes=%.3e mismatchErr=%.3e\n",
                    jacobiResultFour.iterations, multigridResultFour.iterations, multigridErrorFour,
                    maximumCoarseDiagonalMismatch, refreshedResultFour.iterations, resultFiveSingle.iterations,
                    errorFive, bitwiseParityFive ? "PASS" : "FAIL",
                    singularHierarchy.coarsestFactorization.valid ? "true" : "false",
                    neumannHierarchy.coarsestFactorization.valid ? "true" : "false", neumannResult.relativeResidual,
                    mismatchedHierarchyError);
    }

    requireSimulationCondition(
        failures,
        builtLevelFour && rebuiltLevelFour && builtLevelFive && builtInactive && jacobiResultFour.converged &&
            multigridResultFour.converged && refreshedResultFour.converged && resultFiveSingle.converged &&
            resultFiveMulti.converged && multigridResultFour.iterations * 3U <= jacobiResultFour.iterations &&
            multigridErrorFour < 1.0e-10 && inactiveCellsExactZeroFour && maximumCoarseDiagonalMismatch < 1.0e-13 &&
            refreshedErrorFour < 1.0e-10 && errorFive < 1.0e-9 && bitwiseParityFive && inactiveAllZero &&
            singularFallbackClean && neumannFallbackClean && mismatchedHierarchyResult.converged &&
            mismatchedHierarchyError < 1.0e-6,
        "Non-symmetric spherical multigrid preconditioner converges >=3x faster than Jacobi on masked L4/L5 "
        "advection-diffusion, preserves exact 0.0 on inactive cells, matches full rebuild after diagonal-only Newton "
        "refresh (< 1e-13), achieves bitwise 1T == 4T parity on L5, rejects pure-Neumann L4 singularity cleanly, and "
        "guards grid-size mismatches");
}

} // namespace derivean::simulation::test::columnClimateMultigridDetail
