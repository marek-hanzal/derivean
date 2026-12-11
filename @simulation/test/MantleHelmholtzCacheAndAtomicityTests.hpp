#pragma once

#include "MantleDiffusionTestSupport.hpp"
#include "SimulationTestSupport.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/ApplyMantleLateralDiffusion.hpp"
#include "secular-thermal/fn/PrepareMantleConvectionWorkspace.hpp"
#include "secular-thermal/fn/SolveBrinkmanConvectionPotential.hpp"
#include "secular-thermal/fn/VerifyMantleDiffusionSolution.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyMantleHelmholtzCacheAndAtomicityFixtures(int& failureCount) {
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
    std::vector<double> rightHandSide(cellCount, 0.0);
    double rightHandSideNormSquared = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        variableUpperMasses[cellIndex] = (1.0 + 0.15 * direction.coordinateZ) * upperMass;
        const double specific =
            direction.coordinateY > 0.0 ? (15.0 + 5.0 * direction.coordinateX) : (105.0 + 5.0 * direction.coordinateZ);
        northInitialUpper[cellIndex] = specific * variableUpperMasses[cellIndex];
        northInitialLower[cellIndex] = specific * lowerMass;
        northInitialUpperRadiogenic[cellIndex] = (1.0 + 0.4 * direction.coordinateX) * variableUpperMasses[cellIndex];
        const double rightHandSideValue = grid->cellAreasSquareMeters[cellIndex] * direction.coordinateX;
        rightHandSide[cellIndex] = rightHandSideValue;
        rightHandSideNormSquared += rightHandSideValue * rightHandSideValue;
    }

    // 1. Weighted Helmholtz cache validation, exact element-wise mismatch rebuild (including the 120-edge hash
    //    collision pair), pentagon slot-5 safety with scalar NaN, and unweighted mid-loop overflow cache invalidation.
    std::vector<double> mutatedEdges(edgeCount, 2.0 * baseLengthUnit);
    std::vector<double> massRatios(cellCount, 1.0);
    std::vector<double> reusedSolution(cellCount, 0.0);
    const bool scalarNotANumberIgnoredWithPerEdgeSpan = solveScreenedSphericalHelmholtz(
        *grid, workspace, std::numeric_limits<double>::quiet_NaN(), 1.0e-11, 512U, rightHandSide,
        rightHandSideNormSquared, reusedSolution, massRatios, false, mutatedEdges);
    mutatedEdges[0U] = 0.0;
    std::vector<double> reusedAfterZero(cellCount, 0.0);
    std::vector<double> freshAfterZero(cellCount, 0.0);
    const bool zeroMutationRebuilt =
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        reusedAfterZero, massRatios, true, mutatedEdges) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        freshAfterZero, massRatios, false, mutatedEdges) &&
        reusedAfterZero == freshAfterZero;
    mutatedEdges[0U] = std::numeric_limits<double>::quiet_NaN();
    const bool notANumberEdgeRejectedOnReuse =
        !solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                         reusedSolution, massRatios, true, mutatedEdges);
    mutatedEdges[0U] = 2.0 * baseLengthUnit;
    massRatios[0U] = 1.75;
    std::vector<double> reusedAfterMassMutation(cellCount, 0.0);
    std::vector<double> freshAfterMassMutation(cellCount, 0.0);
    const bool recoveredAndMassRebuilt =
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        reusedAfterMassMutation, massRatios, true, mutatedEdges) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        freshAfterMassMutation, massRatios, false, mutatedEdges) &&
        reusedAfterMassMutation == freshAfterMassMutation;
    std::vector<double> reusedScalarSwitch(cellCount, 0.0);
    std::vector<double> freshScalarSwitch(cellCount, 0.0);
    const bool scalarSwitchRebuilt =
        solveScreenedSphericalHelmholtz(*grid, workspace, 0.5 * baseLengthUnit, 1.0e-11, 512U, rightHandSide,
                                        rightHandSideNormSquared, reusedScalarSwitch, massRatios, true) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, 0.5 * baseLengthUnit, 1.0e-11, 512U, rightHandSide,
                                        rightHandSideNormSquared, freshScalarSwitch, massRatios, false) &&
        reusedScalarSwitch == freshScalarSwitch;
    std::vector<double> collisionFirstEdges(edgeCount, 0.0);
    std::vector<double> collisionSecondEdges(edgeCount, 0.0);
    collisionFirstEdges[edgeCount - 2U] = 100'000'000'000.0;
    collisionFirstEdges[edgeCount - 1U] = 100'000'000'000.0;
    collisionSecondEdges[edgeCount - 2U] = 101'000'000'000.0;
    collisionSecondEdges[edgeCount - 1U] = 48'428'941'760.0;
    std::vector<double> collisionFirstSolution(cellCount, 0.0);
    std::vector<double> collisionReusedSecond(cellCount, 0.0);
    std::vector<double> collisionFreshSecond(cellCount, 0.0);
    const bool exactCacheNoHashCollision =
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        collisionFirstSolution, {}, false, collisionFirstEdges) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        collisionReusedSecond, {}, true, collisionSecondEdges) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, 1.0, 1.0e-11, 512U, rightHandSide, rightHandSideNormSquared,
                                        collisionFreshSecond, {}, false, collisionSecondEdges) &&
        collisionReusedSecond == collisionFreshSecond && collisionReusedSecond != collisionFirstSolution;
    const double minimumEdgeRatioSum =
        *std::min_element(workspace.cellEdgeRatioSums.begin(), workspace.cellEdgeRatioSums.end());
    const double midLoopOverflowLengthSquared = 0.9999 * (std::numeric_limits<double>::max() / minimumEdgeRatioSum);
    std::vector<double> unweightedInitialSolution(cellCount, 0.0);
    std::vector<double> unweightedOverflowAttempt(cellCount, 0.0);
    std::vector<double> unweightedRetrySolution(cellCount, 0.0);
    std::vector<double> unweightedFreshSolution(cellCount, 0.0);
    MantleConvectionWorkspace freshWorkspace{};
    prepareMantleConvectionWorkspace(*grid, freshWorkspace);
    const bool unweightedOverflowInvalidatedCache =
        solveScreenedSphericalHelmholtz(*grid, workspace, baseLengthUnit, 1.0e-11, 512U, rightHandSide,
                                        rightHandSideNormSquared, unweightedInitialSolution) &&
        !solveScreenedSphericalHelmholtz(*grid, workspace, midLoopOverflowLengthSquared, 1.0e-11, 512U, rightHandSide,
                                         rightHandSideNormSquared, unweightedOverflowAttempt) &&
        solveScreenedSphericalHelmholtz(*grid, workspace, baseLengthUnit, 1.0e-11, 512U, rightHandSide,
                                        rightHandSideNormSquared, unweightedRetrySolution) &&
        solveScreenedSphericalHelmholtz(*grid, freshWorkspace, baseLengthUnit, 1.0e-11, 512U, rightHandSide,
                                        rightHandSideNormSquared, unweightedFreshSolution) &&
        unweightedRetrySolution == unweightedFreshSolution;

    // 2. Atomic rejection across all 4 full diffusion output vectors: extreme +-DBL_MAX/4 enthalpy overflow,
    //    strictly non-negative mid-solve field #4 overflow (passing pre-validation), late NaN, and edge overflow.
    std::vector<double> northCapEdges(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        if (grid->cellDirections[edge.firstCellIndex].coordinateY > 0.35 &&
            grid->cellDirections[edge.secondCellIndex].coordinateY > 0.35) {
            northCapEdges[edgeIndex] = 0.4 * baseLengthUnit;
        }
    }
    const std::vector<double> unitMasses(cellCount, 1.0);
    const double quarterMaximum = 0.25 * std::numeric_limits<double>::max();
    std::vector<double> extremeUpper(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        extremeUpper[cellIndex] = (cellIndex % 2U == 0U) ? quarterMaximum : -quarterMaximum;
    }
    auto extremeLower = extremeUpper;
    const auto extremeUpperStart = extremeUpper;
    const auto extremeLowerStart = extremeLower;
    const bool extremeOverflowAtomic = !applyConservativeMantleLateralDiffusion(
                                           *grid, northCapEdges, unitMasses, extremeUpper, extremeLower, workspace) &&
                                       extremeUpper == extremeUpperStart && extremeLower == extremeLowerStart;

    auto lateUpper = northInitialUpper;
    auto lateLower = northInitialLower;
    auto lateUpperRadiogenic = northInitialUpperRadiogenic;
    // Strictly non-negative 1e160 stays finite through pre-validation and component inventory (~1e173) so Fields 1-3
    // (upper enthalpy, upper HPE, lower enthalpy) all solve into scratch before Field #4 overflows norm squaring.
    std::vector<double> lateLowerRadiogenic(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; cellIndex += 2U) {
        lateLowerRadiogenic[cellIndex] = 1.0e160;
    }
    const auto lateLowerRadiogenicStart = lateLowerRadiogenic;
    auto overflowEdges = northCapEdges;
    overflowEdges[0U] = 1.0e308;
    std::fill(workspace.upperSpecificRadiogenic.begin(), workspace.upperSpecificRadiogenic.end(), 0.0);
    std::fill(workspace.lowerSpecificEnthalpies.begin(), workspace.lowerSpecificEnthalpies.end(), 0.0);
    std::fill(workspace.lowerSpecificRadiogenic.begin(), workspace.lowerSpecificRadiogenic.end(), 0.0);
    const bool midSolveFieldFourAtomic =
        !applyConservativeMantleLateralDiffusion(*grid, northCapEdges, variableUpperMasses, lateUpper, lateLower,
                                                 workspace, lateUpperRadiogenic, lateLowerRadiogenic) &&
        workspace.upperSpecificRadiogenic != northInitialUpperRadiogenic &&
        workspace.lowerSpecificEnthalpies != northInitialLower &&
        workspace.lowerSpecificRadiogenic == lateLowerRadiogenicStart && lateUpper == northInitialUpper &&
        lateLower == northInitialLower && lateUpperRadiogenic == northInitialUpperRadiogenic &&
        lateLowerRadiogenic == lateLowerRadiogenicStart;
    lateLowerRadiogenic.back() = std::numeric_limits<double>::quiet_NaN();
    const bool lateAndOverflowAtomic =
        midSolveFieldFourAtomic &&
        !applyConservativeMantleLateralDiffusion(*grid, northCapEdges, variableUpperMasses, lateUpper, lateLower,
                                                 workspace, lateUpperRadiogenic, lateLowerRadiogenic) &&
        lateUpper == northInitialUpper && lateLower == northInitialLower &&
        lateUpperRadiogenic == northInitialUpperRadiogenic && std::isnan(lateLowerRadiogenic.back()) &&
        std::equal(lateLowerRadiogenic.begin(), lateLowerRadiogenic.end() - 1, lateLowerRadiogenicStart.begin()) &&
        !applyConservativeMantleLateralDiffusion(*grid, overflowEdges, variableUpperMasses, lateUpper, lateLower,
                                                 workspace) &&
        lateUpper == northInitialUpper && lateLower == northInitialLower;

    // 3. Mixed-stiffness FP64 conditioning loss (Fo_stiff = 1e15 adjacent to Fo_moderate = 0.4) must reject atomically
    //    via post-commit written-field PDE verification rather than silently committing an O(1)-inaccurate field.
    std::vector<double> mixedStiffnessEdges(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = workspace.compactEdges[edgeIndex];
        const double firstCoordinateY = grid->cellDirections[edge.firstCellIndex].coordinateY;
        const double secondCoordinateY = grid->cellDirections[edge.secondCellIndex].coordinateY;
        if (firstCoordinateY > 0.35 && secondCoordinateY > 0.35) {
            mixedStiffnessEdges[edgeIndex] = (grid->cellDirections[edge.firstCellIndex].coordinateX > 0.0 &&
                                              grid->cellDirections[edge.secondCellIndex].coordinateX > 0.0)
                                                 ? (1.0e15 * baseLengthUnit)
                                                 : (0.4 * baseLengthUnit);
        }
    }
    auto mixedUpper = northInitialUpper;
    auto mixedLower = northInitialLower;
    const bool mixedStiffnessRejectedAtomically =
        !applyConservativeMantleLateralDiffusion(*grid, mixedStiffnessEdges, unitMasses, mixedUpper, mixedLower,
                                                 workspace) &&
        mixedUpper == northInitialUpper && mixedLower == northInitialLower;

    // 4. Capacity-weighted Poincare collapse guard: rejects 4-cell bottlenecks and preserves spherical polar contrast.
    std::vector<double> bottleneckMasses(cellCount, 1.0e-4);
    std::vector<double> bottleneckUpper(cellCount, 0.0);
    std::vector<double> bottleneckLower(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateY = grid->cellDirections[cellIndex].coordinateY;
        if (std::abs(coordinateY) > 0.65) {
            bottleneckMasses[cellIndex] = 1.0;
        }
        const double specific = coordinateY > 0.0 ? 1.0 : 0.0;
        bottleneckUpper[cellIndex] = specific * bottleneckMasses[cellIndex];
        bottleneckLower[cellIndex] = specific;
    }
    const auto bottleneckStartUpper = bottleneckUpper;
    const std::vector<double> bottleneckEdges(edgeCount, 2.0e3 * baseLengthUnit);
    const bool bottleneckSolved = applyConservativeMantleLateralDiffusion(*grid, bottleneckEdges, bottleneckMasses,
                                                                          bottleneckUpper, bottleneckLower, workspace);
    const double bottleneckResidual = computeWrittenMantleDiffusionResidual(
        *grid, workspace, bottleneckEdges, bottleneckMasses, bottleneckStartUpper, bottleneckUpper);
    double minimumPolarSpecific = 1.0;
    double maximumPolarSpecific = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (bottleneckMasses[cellIndex] == 1.0) {
            minimumPolarSpecific = std::min(minimumPolarSpecific, bottleneckUpper[cellIndex]);
            maximumPolarSpecific = std::max(maximumPolarSpecific, bottleneckUpper[cellIndex]);
        }
    }
    const bool bottleneckPreservedContrast = !satisfiesAsymptoticEquilibriumCollapseBound(4U, 0.2, 2.0, 1.0e-12) &&
                                             !satisfiesAsymptoticEquilibriumCollapseBound(4U, 6.4e11, 2.0e12, 1.0) &&
                                             bottleneckSolved && bottleneckResidual < 1.0e-8 &&
                                             (maximumPolarSpecific - minimumPolarSpecific) > 0.1;

    requireSimulationCondition(
        failureCount,
        scalarNotANumberIgnoredWithPerEdgeSpan && zeroMutationRebuilt && notANumberEdgeRejectedOnReuse &&
            recoveredAndMassRebuilt && scalarSwitchRebuilt && exactCacheNoHashCollision &&
            unweightedOverflowInvalidatedCache && extremeOverflowAtomic && lateAndOverflowAtomic &&
            mixedStiffnessRejectedAtomically && bottleneckPreservedContrast,
        "Exact Helmholtz caches, mixed-stiffness rejection, Poincare bottleneck guard, and atomic field-#4 rollback "
        "hold across all 4 vectors");
}

} // namespace derivean::simulation::test
