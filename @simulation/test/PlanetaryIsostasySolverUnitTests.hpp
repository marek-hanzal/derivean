#pragma once

#include "PlanetaryIsostasyPlateIsolationUnitTests.hpp"

#include "planetary-isostasy/fn/SolveFlexuralHelmholtzSystem.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <utility>
#include <vector>

namespace derivean::simulation::test {

inline void verifyScaleInvariantHelmholtzSolverAndNonNegativeBalance(int& failureCount) {
    using namespace planetaryIsostasy;
    // 1. Direct solver verification across non-finite, zero, 1e160/1e-165/1e-300, asymmetric/invalid topology,
    //    binary64 residual-floor stiff pairs at BOTH A=[1,1] and A=[1e10,1e10] (c/A=1e5), and late commit-on-success.
    const auto makeTwoCellGraph = [](double areaSquareMeters, double conductanceSquareMeters) {
        CompressedFlexuralGraph graph{};
        graph.rowOffsets = {0U, 1U, 2U};
        graph.neighborCellIndices = {1U, 0U};
        graph.neighborConductancesSquareMeters = {conductanceSquareMeters, conductanceSquareMeters};
        graph.diagonalEntriesSquareMeters = {areaSquareMeters + conductanceSquareMeters,
                                             areaSquareMeters + conductanceSquareMeters};
        return graph;
    };
    const std::array<double, 2> unitAreas = {1.0e10, 1.0e10};
    const auto equalConductanceGraph = makeTwoCellGraph(1.0e10, 1.0e10);
    const std::array<double, 2> sentinelOutput = {123.456, -789.012};
    std::array<double, 2> solution = sentinelOutput;

    const std::array<double, 2> nonFiniteRightHandSide = {std::numeric_limits<double>::quiet_NaN(), 0.0};
    const bool rejectedNonFinite = !solveFlexuralHelmholtzSystem(2U, unitAreas.data(), equalConductanceGraph,
                                                                 nonFiniteRightHandSide.data(), solution.data());
    const std::array<double, 2> zeroAreas = {0.0, 1.0e10};
    const std::array<double, 2> unitRightHandSide = {1.0, 0.0};
    const bool rejectedZeroArea = !solveFlexuralHelmholtzSystem(2U, zeroAreas.data(), equalConductanceGraph,
                                                                unitRightHandSide.data(), solution.data());
    CompressedFlexuralGraph outOfBoundsGraph = equalConductanceGraph;
    outOfBoundsGraph.neighborCellIndices[0U] = 9U;
    const bool rejectedBadNeighbor = !solveFlexuralHelmholtzSystem(2U, unitAreas.data(), outOfBoundsGraph,
                                                                   unitRightHandSide.data(), solution.data());
    CompressedFlexuralGraph asymmetricGraph{};
    asymmetricGraph.rowOffsets = {0U, 1U, 1U};
    asymmetricGraph.neighborCellIndices = {1U};
    asymmetricGraph.neighborConductancesSquareMeters = {1.0e10};
    asymmetricGraph.diagonalEntriesSquareMeters = {2.0e10, 1.0e10};
    const bool rejectedAsymmetric =
        !solveFlexuralHelmholtzSystem(2U, unitAreas.data(), asymmetricGraph, unitRightHandSide.data(), solution.data());
    // Diagonal system areas [1, 0.5], rhs [1, 1e308]: cell 0 rescales cleanly, cell 1 overflows -> sentinel untouched.
    const std::array<double, 2> diagonalAreas = {1.0, 0.5};
    const std::array<double, 2> overflowRightHandSide = {1.0, 1.0e308};
    CompressedFlexuralGraph diagonalGraph{};
    diagonalGraph.rowOffsets = {0U, 0U, 0U};
    diagonalGraph.diagonalEntriesSquareMeters = {1.0, 0.5};
    solution = sentinelOutput;
    const bool rejectedLateOverflow = !solveFlexuralHelmholtzSystem(2U, diagonalAreas.data(), diagonalGraph,
                                                                    overflowRightHandSide.data(), solution.data());
    const bool preservedSentinelOnLateOverflow = solution == sentinelOutput;

    const std::array<double, 2> zeroRightHandSide = {0.0, 0.0};
    const bool solvedZero = solveFlexuralHelmholtzSystem(2U, unitAreas.data(), equalConductanceGraph,
                                                         zeroRightHandSide.data(), solution.data()) &&
                            solution[0U] == 0.0 && solution[1U] == 0.0;

    bool scaledSolvesExact = true;
    for (const double forceScale : {1.0e160, 1.0e-165, 1.0e-300}) {
        const std::array<double, 2> rightHandSide = {forceScale, 0.0};
        const bool succeeded = solveFlexuralHelmholtzSystem(2U, unitAreas.data(), equalConductanceGraph,
                                                            rightHandSide.data(), solution.data());
        const double expectedFirst = (2.0 / 3.0) * (forceScale / 1.0e10);
        const double expectedSecond = (1.0 / 3.0) * (forceScale / 1.0e10);
        scaledSolvesExact &= succeeded && isWithinTolerance(solution[0U], expectedFirst, 1.0e-11 * expectedFirst) &&
                             isWithinTolerance(solution[1U], expectedSecond, 1.0e-11 * expectedSecond);
    }

    // Both A=[1,1] (binary64 floor ~2.36e-12 > 1e-12) and A=[1e10,1e10] at c/A=1e5 match exact per-cell solutions.
    bool stiffPairsExact = true;
    for (const auto [areaScale, forceScale] : {std::pair{1.0, 1.0}, std::pair{1.0e10, 1.0e12}}) {
        const double conductance = 1.0e5 * areaScale;
        const std::array<double, 2> areas = {areaScale, areaScale};
        const std::array<double, 2> rightHandSide = {forceScale, 0.0};
        const auto stiffGraph = makeTwoCellGraph(areaScale, conductance);
        const bool succeeded =
            solveFlexuralHelmholtzSystem(2U, areas.data(), stiffGraph, rightHandSide.data(), solution.data());
        const double denominator = areaScale * (areaScale + 2.0 * conductance);
        const double expectedFirst = ((areaScale + conductance) * forceScale) / denominator;
        const double expectedSecond = (conductance * forceScale) / denominator;
        stiffPairsExact &= succeeded && isWithinTolerance(solution[0U], expectedFirst, 1.0e-12 * expectedFirst) &&
                           isWithinTolerance(solution[1U], expectedSecond, 1.0e-12 * expectedSecond);
    }

    // 2. Range-safe harmonic mean (R=0, Te=30 km, g=1e-300 -> alpha^2 ~= 1.427e160 where 2*a*b overflows):
    //    well-scaled areas (A = alpha^2 -> c/A = 1) yield exact 2/3 : 1/3 split; singular c/A = 1e150 rejects
    //    atomically.
    const double standardGravity = gravity::standardGravityMetersPerSecondSquared;
    const crustEvolution::CrustCellState matureBasalt = makeIsostasyBasaltTestCell(100.0e6, 500.0);
    const secularThermal::SecularThermalCellState coldThermal{.mantlePotentialTemperatureKelvin = 1'600.0,
                                                              .surfaceTemperatureKelvin = 288.0};
    const double extremeAlphaSquared = computeFlexuralParameterSquaredMetersSquared(30'000.0, 1.0e-300, 0.0);
    sphere::VoronoiSphereGrid extremeHarmonicGrid{
        .totalCellCount = 3U,
        .totalSurfaceAreaSquareMeters = 3.0 * extremeAlphaSquared,
        .cellAreasSquareMeters = {extremeAlphaSquared, extremeAlphaSquared, extremeAlphaSquared},
        .edges = {{.firstCellIndex = 0U,
                   .secondCellIndex = 1U,
                   .edgeLengthMeters = 100'000.0,
                   .centerDistanceMeters = 100'000.0},
                  {.firstCellIndex = 1U,
                   .secondCellIndex = 2U,
                   .edgeLengthMeters = 100'000.0,
                   .centerDistanceMeters = 100'000.0}}};
    const std::vector<secularThermal::SecularThermalCellState> threeColdThermal(3U, coldThermal);
    std::vector<tectonicPlates::TectonicPlateCellState> threePlates(3U);
    threePlates[0U].plateIdentifier = 2U;
    threePlates[1U].plateIdentifier = 1U;
    threePlates[2U].plateIdentifier = 1U;
    crustEvolution::CrustPlanetState harmonicCrust{
        .cells = std::vector<crustEvolution::CrustCellState>(3U, matureBasalt),
        .edges = {{crustEvolution::CrustBoundaryRole::OceanicSubduction, 1, 0, 1.0e12},
                  {crustEvolution::CrustBoundaryRole::Interior, 0, 0, 0.0}}};
    crustEvolution::CrustColumnStratigraphy thirtyKilometerElasticStratigraphy{};
    thirtyKilometerElasticStratigraphy.totalLithosphereThicknessMeters =
        30'000.0 * (1'600.0 - 288.0) / (lithosphereElasticIsothermKelvin - 288.0);
    const std::vector<crustEvolution::CrustColumnStratigraphy> harmonicStratigraphies(
        3U, thirtyKilometerElasticStratigraphy);
    std::vector<double> harmonicDistributedForces;
    const bool harmonicSolved =
        distributeSubductionTrenchFlexuralForces(extremeHarmonicGrid, threeColdThermal, threePlates, harmonicCrust,
                                                 harmonicStratigraphies, 1.0e-300, harmonicDistributedForces);
    sphere::VoronoiSphereGrid singularStiffnessGrid = extremeHarmonicGrid;
    singularStiffnessGrid.totalSurfaceAreaSquareMeters = 3.0e10;
    singularStiffnessGrid.cellAreasSquareMeters = {1.0e10, 1.0e10, 1.0e10};
    std::vector<double> singularSentinel = {9.0, 8.0, 7.0};
    const bool rejectedSingularOperator =
        !distributeSubductionTrenchFlexuralForces(singularStiffnessGrid, threeColdThermal, threePlates, harmonicCrust,
                                                  harmonicStratigraphies, 1.0e-300, singularSentinel);
    const bool harmonicCoupled =
        harmonicSolved && harmonicDistributedForces.size() == 3U && std::isfinite(extremeAlphaSquared) &&
        extremeAlphaSquared > 1.0e159 &&
        isWithinTolerance(harmonicDistributedForces[1U], (2.0 / 3.0) * 1.0e17, 1.0e-11 * 1.0e17) &&
        isWithinTolerance(harmonicDistributedForces[2U], (1.0 / 3.0) * 1.0e17, 1.0e-11 * 1.0e17) &&
        rejectedSingularOperator && singularSentinel == std::vector<double>{9.0, 8.0, 7.0};

    // Post-rescale residual guard: A=[1,1], c=2^50, rhs=[1.3,0] meets normalized tolerance but rescaling amplifies
    // flux cancellation above 1e-6 -> direct solver rejects atomically and preserves caller sentinel.
    const std::array<double, 2> unitPairAreas = {1.0, 1.0};
    const std::array<double, 2> postRescaleRightHandSide = {1.3, 0.0};
    const auto postRescaleStiffGraph = makeTwoCellGraph(1.0, std::ldexp(1.0, 50));
    solution = sentinelOutput;
    const bool rejectedPostRescaleDrift = !solveFlexuralHelmholtzSystem(
        2U, unitPairAreas.data(), postRescaleStiffGraph, postRescaleRightHandSide.data(), solution.data());
    const bool preservedSentinelOnPostRescaleDrift = solution == sentinelOutput;

    // Mantissa/exponent safe division (A*k overflow, 2*F/1.5 overflow, subnormal A=F=denorm_min) + large-R membrane.
    const double hugeArea = 1.0e305;
    const double hugeForce = 1.0e308;
    const auto hugeColumn = evaluateColumnEquilibriumIsostasy(coldThermal, matureBasalt, 1'600.0, standardGravity,
                                                              hugeForce, hugeArea, true, true, 0.0);
    const double expectedHugeDepression =
        -((hugeForce / hugeArea) * subductionTrenchFlexuralLoadMultiplier) /
        (tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter * standardGravity);
    const double gravityForOnePointFiveStiffness =
        1.5 / tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const auto nearMaximumQuotientColumn = evaluateColumnEquilibriumIsostasy(
        coldThermal, matureBasalt, 1'600.0, gravityForOnePointFiveStiffness, 1.5e308, 1.5, true, true, 0.0);
    const double expectedNearMaximumDepression = -((1.5e308 / 1.5) * (2.0 / 1.5));
    const double smallestSubnormal = std::numeric_limits<double>::denorm_min();
    const auto subnormalQuotientColumn =
        evaluateColumnEquilibriumIsostasy(coldThermal, matureBasalt, 1'600.0, gravityForOnePointFiveStiffness,
                                          smallestSubnormal, smallestSubnormal, true, true, 0.0);
    const double hugeRadiusMembraneStiffness =
        computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(30'000.0, 0.0, 1.0e155);
    const double hugeRadiusFlexuralSquared = computeFlexuralParameterSquaredMetersSquared(30'000.0, 0.0, 1.0e155);
    const double underflowedMembraneStiffness =
        computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(30'000.0, 0.0, 1.0e200);
    const double underflowedFlexuralSquared = computeFlexuralParameterSquaredMetersSquared(30'000.0, 0.0, 1.0e200);
    const auto underflowedDepressionColumn =
        evaluateColumnEquilibriumIsostasy(coldThermal, matureBasalt, 1'600.0, 1.0e236, 1.0, 1.0e100, true, true, 0.0);
    const double expectedHugeRadiusFlexuralSquared =
        (30'000.0 * 1.0e155) / std::sqrt(3.0 * (1.0 - lithospherePoissonsRatio * lithospherePoissonsRatio));
    const bool mantissaExponentScalingPassed =
        isWithinTolerance(hugeColumn.trenchFlexureMeters, expectedHugeDepression,
                          1.0e-12 * std::abs(expectedHugeDepression)) &&
        isWithinTolerance(nearMaximumQuotientColumn.trenchFlexureMeters, expectedNearMaximumDepression,
                          1.0e-12 * std::abs(expectedNearMaximumDepression)) &&
        isWithinTolerance(subnormalQuotientColumn.trenchFlexureMeters, -4.0 / 3.0, 1.0e-12) &&
        !std::isfinite(underflowedDepressionColumn.trenchFlexureMeters) &&
        isWithinTolerance(hugeRadiusMembraneStiffness, 2.1e-295, 1.0e-11 * 2.1e-295) &&
        isWithinTolerance(hugeRadiusFlexuralSquared, expectedHugeRadiusFlexuralSquared,
                          1.0e-11 * expectedHugeRadiusFlexuralSquared) &&
        std::isnan(underflowedMembraneStiffness) && std::isnan(underflowedFlexuralSquared);

    const auto runEightCellChain = [&](double surfaceTemperatureKelvin, double cellWidthMeters, double gravity) {
        sphere::VoronoiSphereGrid chainGrid{.totalCellCount = 8U,
                                            .totalSurfaceAreaSquareMeters = 8.0 * 100'000.0 * cellWidthMeters,
                                            .cellAreasSquareMeters =
                                                std::vector<double>(8U, 100'000.0 * cellWidthMeters)};
        chainGrid.edges.resize(7U);
        for (std::size_t edgeIndex = 0U; edgeIndex < 7U; ++edgeIndex) {
            chainGrid.edges[edgeIndex] = {.firstCellIndex = static_cast<std::uint32_t>(edgeIndex),
                                          .secondCellIndex = static_cast<std::uint32_t>(edgeIndex + 1U),
                                          .edgeLengthMeters = 100'000.0,
                                          .centerDistanceMeters = cellWidthMeters};
        }
        const std::vector<secularThermal::SecularThermalCellState> thermal(
            8U, {.mantlePotentialTemperatureKelvin = 1'600.0, .surfaceTemperatureKelvin = surfaceTemperatureKelvin});
        std::vector<tectonicPlates::TectonicPlateCellState> plates(8U);
        for (std::size_t cellIndex = 0U; cellIndex < 8U; ++cellIndex) {
            plates[cellIndex].plateIdentifier = cellIndex == 0U ? 2U : 1U;
        }
        crustEvolution::CrustPlanetState crust{.cells = std::vector<crustEvolution::CrustCellState>(8U, matureBasalt),
                                               .edges = std::vector<crustEvolution::CrustEdgeState>(7U)};
        crust.edges[0U] = {crustEvolution::CrustBoundaryRole::OceanicSubduction, 1, 0, 6.0e12};
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(chainGrid);
        const bool succeeded = advancePlanetaryIsostasyPlanetState(chainGrid, thermal, plates, crust, 1'600.0, gravity,
                                                                   true, true, 1.0e15, state);
        bool allNonPositive = succeeded;
        for (const auto& cell : state.cells) {
            allNonPositive &= cell.trenchFlexureMeters <= 0.0;
        }
        const double expectedForce = -subductionTrenchFlexuralLoadMultiplier * 6.0e12 * 100'000.0;
        const double force = integrateRestoringForceNewtons(chainGrid, thermal, crust, state, gravity);
        return std::pair{allNonPositive && isWithinTolerance(force, expectedForce, 1.0e-11 * std::abs(expectedForce)),
                         state.cells[2U].trenchFlexureMeters};
    };
    const auto [coldChainValid, coldNeighborDepth] = runEightCellChain(288.0, 200'000.0, standardGravity);
    const auto [isothermBoundaryValid, isothermBoundaryNeighbor] =
        runEightCellChain(lithosphereElasticIsothermKelvin, 50'000.0, standardGravity);
    const auto [hotChainValid, hotNeighborDepth] = runEightCellChain(900.0, 50'000.0, 3.72);
    requireSimulationCondition(
        failureCount,
        rejectedNonFinite && rejectedZeroArea && rejectedBadNeighbor && rejectedAsymmetric && rejectedLateOverflow &&
            preservedSentinelOnLateOverflow && rejectedPostRescaleDrift && preservedSentinelOnPostRescaleDrift &&
            solvedZero && scaledSolvesExact && stiffPairsExact && harmonicCoupled && mantissaExponentScalingPassed &&
            coldChainValid && coldNeighborDepth < 0.0 && isothermBoundaryValid && isothermBoundaryNeighbor == 0.0 &&
            hotChainValid && hotNeighborDepth == 0.0 &&
            computeEffectiveElasticLithosphereThicknessMeters(lithosphereElasticIsothermKelvin, 1'600.0, 80'000.0) ==
                0.0 &&
            computeEffectiveElasticLithosphereThicknessMeters(lithosphereElasticIsothermKelvin,
                                                              lithosphereElasticIsothermKelvin, 80'000.0) == 0.0,
        "Helmholtz solver guards symmetry/sentinels/post-rescale residual/binary64 floor, frexp/ldexp scaling "
        "(1.5e308, denorm_min, R=1e155/1e200), and non-negative balance through Te -> 0");
}

} // namespace derivean::simulation::test
