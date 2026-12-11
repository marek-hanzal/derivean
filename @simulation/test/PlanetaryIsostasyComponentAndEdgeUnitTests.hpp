#pragma once

#include "PlanetaryIsostasyPlateIsolationUnitTests.hpp"

#include "planetary-isostasy/fn/BuildFlexuralGraph.hpp"
#include "planetary-isostasy/fn/SolveFlexuralHelmholtzSystem.hpp"

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyDisconnectedPlateComponentsAndSingleGraphConsistency(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double standardGravity = gravity::standardGravityMetersPerSecondSquared;
    const secularThermal::SecularThermalCellState coolThermal{.mantlePotentialTemperatureKelvin = 1'600.0,
                                                              .surfaceTemperatureKelvin = 288.0};
    const CrustCellState matureBasalt = makeIsostasyBasaltTestCell(100.0e6, 500.0);
    const auto stratigraphy = evaluateCrustColumnStratigraphy(matureBasalt, 1'600.0, 288.0, 0.0, standardGravity);
    const double elasticMeters =
        computeEffectiveElasticLithosphereThicknessMeters(288.0, 1'600.0, stratigraphy.totalLithosphereThicknessMeters);
    const double flexuralSquared = computeFlexuralParameterSquaredMetersSquared(elasticMeters, standardGravity, 0.0);

    // 1. Per-connected-component independence (P2-2): two disconnected plates — plate 1 (isolated cell 0 with sweeping
    //    remote load across 1e-13..1e+13) and plate 2 (conducting pair cells 1-2 with c/A = 1 receiving weak load
    //    1e-13 across trench edge 3-1). Weak plate must ALWAYS split exact 2:1 bit-identically regardless of remote
    //    load.
    const double unitAreaSquareMeters = flexuralSquared;
    const double unitEdgeMeters = std::sqrt(unitAreaSquareMeters);
    const auto makeMeshEdge = [](std::uint32_t firstIndex, std::uint32_t secondIndex, double edgeLengthMeters,
                                 double centerDistanceMeters) {
        return sphere::VoronoiSphereEdge{.firstCellIndex = firstIndex,
                                         .secondCellIndex = secondIndex,
                                         .edgeLengthMeters = edgeLengthMeters,
                                         .centerDistanceMeters = centerDistanceMeters};
    };
    sphere::VoronoiSphereGrid disconnectedGrid{.totalCellCount = 4U,
                                               .totalSurfaceAreaSquareMeters = 4.0 * unitAreaSquareMeters,
                                               .cellAreasSquareMeters = std::vector<double>(4U, unitAreaSquareMeters),
                                               .edges = {makeMeshEdge(0U, 3U, unitEdgeMeters, unitEdgeMeters),
                                                         makeMeshEdge(3U, 1U, unitEdgeMeters, unitEdgeMeters),
                                                         makeMeshEdge(1U, 2U, unitEdgeMeters, unitEdgeMeters)}};
    const std::vector<secularThermal::SecularThermalCellState> disconnectedThermal(4U, coolThermal);
    std::vector<tectonicPlates::TectonicPlateCellState> disconnectedPlates(4U);
    disconnectedPlates[0U].plateIdentifier = 1U;
    disconnectedPlates[1U].plateIdentifier = 2U;
    disconnectedPlates[2U].plateIdentifier = 2U;
    disconnectedPlates[3U].plateIdentifier = 3U;
    const std::vector<CrustColumnStratigraphy> disconnectedStratigraphies(4U, stratigraphy);
    const double weakLineForcePerMeter = 1.0e-13 / unitEdgeMeters;

    bool componentIndependencePassed = true;
    double baselineCellOneForce = 0.0;
    double baselineCellTwoForce = 0.0;
    double baselineCellOneFlexure = 0.0;
    double baselineCellTwoFlexure = 0.0;
    bool hasBaseline = false;
    for (const double remoteTotalForceNewtons : {1.0, 1.0e13, 1.0e-13}) {
        CrustPlanetState crust{
            .cells = std::vector<CrustCellState>(4U, matureBasalt),
            .edges = {{CrustBoundaryRole::OceanicSubduction, -1, 0, remoteTotalForceNewtons / unitEdgeMeters},
                      {CrustBoundaryRole::OceanicSubduction, 1, 0, weakLineForcePerMeter},
                      {CrustBoundaryRole::Interior, 0, 0, 0.0}}};
        std::vector<double> distributedForces;
        const bool distributionSucceeded =
            distributeSubductionTrenchFlexuralForces(disconnectedGrid, disconnectedThermal, disconnectedPlates, crust,
                                                     disconnectedStratigraphies, standardGravity, distributedForces);
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(disconnectedGrid);
        const bool advanceSucceeded =
            advancePlanetaryIsostasyPlanetState(disconnectedGrid, disconnectedThermal, disconnectedPlates, crust,
                                                1'600.0, standardGravity, true, true, 1.0e15, state);
        const double expectedFirst = (2.0 / 3.0) * 1.0e-13;
        const double expectedSecond = (1.0 / 3.0) * 1.0e-13;
        const bool validOutputSizes =
            distributionSucceeded && advanceSucceeded && distributedForces.size() == 4U && state.cells.size() == 4U;
        componentIndependencePassed &= validOutputSizes;
        if (validOutputSizes) {
            componentIndependencePassed &=
                isWithinTolerance(distributedForces[0U], remoteTotalForceNewtons, 1.0e-12 * remoteTotalForceNewtons) &&
                isWithinTolerance(distributedForces[1U], expectedFirst, 1.0e-12 * expectedFirst) &&
                isWithinTolerance(distributedForces[2U], expectedSecond, 1.0e-12 * expectedSecond) &&
                distributedForces[3U] == 0.0;
            if (!hasBaseline) {
                baselineCellOneForce = distributedForces[1U];
                baselineCellTwoForce = distributedForces[2U];
                baselineCellOneFlexure = state.cells[1U].trenchFlexureMeters;
                baselineCellTwoFlexure = state.cells[2U].trenchFlexureMeters;
                hasBaseline = true;
            } else {
                componentIndependencePassed &= std::bit_cast<std::uint64_t>(distributedForces[1U]) ==
                                                   std::bit_cast<std::uint64_t>(baselineCellOneForce) &&
                                               std::bit_cast<std::uint64_t>(distributedForces[2U]) ==
                                                   std::bit_cast<std::uint64_t>(baselineCellTwoForce) &&
                                               std::bit_cast<std::uint64_t>(state.cells[1U].trenchFlexureMeters) ==
                                                   std::bit_cast<std::uint64_t>(baselineCellOneFlexure) &&
                                               std::bit_cast<std::uint64_t>(state.cells[2U].trenchFlexureMeters) ==
                                                   std::bit_cast<std::uint64_t>(baselineCellTwoFlexure);
            }
        }
    }
    requireSimulationCondition(
        failureCount, componentIndependencePassed,
        "Connected-component partitioning keeps disconnected plates bit-identically independent across 26 orders of "
        "remote load magnitude");

    // 2. Single unified validated graph vs corrupted incidence cache (P2-5) + atomic commit-on-success sentinel (P2-6).
    //    Three-cell trench+interior fixture (c/A = 1 on edge 1-2); omit interior edge from BOTH incidence rows and then
    //    from ONE row only. Both solve and flux reconstruction derive from grid.edges -> exact 2/3 : 1/3 split.
    sphere::VoronoiSphereGrid threeCellGrid{.totalCellCount = 3U,
                                            .totalSurfaceAreaSquareMeters = 3.0 * unitAreaSquareMeters,
                                            .cellAreasSquareMeters = std::vector<double>(3U, unitAreaSquareMeters),
                                            .edges = {makeMeshEdge(0U, 1U, unitEdgeMeters, unitEdgeMeters),
                                                      makeMeshEdge(1U, 2U, unitEdgeMeters, unitEdgeMeters)}};
    const std::vector<secularThermal::SecularThermalCellState> threeThermal(3U, coolThermal);
    std::vector<tectonicPlates::TectonicPlateCellState> threePlates(3U);
    threePlates[0U].plateIdentifier = 2U;
    threePlates[1U].plateIdentifier = 1U;
    threePlates[2U].plateIdentifier = 1U;
    const std::vector<CrustColumnStratigraphy> threeStratigraphies(3U, stratigraphy);
    const double totalThreeCellLoad = 1.0e12;
    CrustPlanetState threeCrust{
        .cells = std::vector<CrustCellState>(3U, matureBasalt),
        .edges = {{CrustBoundaryRole::OceanicSubduction, 1, 0, totalThreeCellLoad / unitEdgeMeters},
                  {CrustBoundaryRole::Interior, 0, 0, 0.0}}};

    // Case A: interior edge 1 omitted from BOTH incidence rows 1 and 2.
    sphere::VoronoiSphereGrid omittedBothGrid = threeCellGrid;
    omittedBothGrid.cellPolygonVertexCounts = {1U, 1U, 0U};
    omittedBothGrid.cellIncidentEdgeIndices = {{{0U}}, {{0U}}, {{0U}}};
    omittedBothGrid.cellIncidentEdgeSigns = {{{1}}, {{-1}}, {{0}}};
    std::vector<double> distributedOmittedBoth;
    const bool omittedBothSucceeded =
        distributeSubductionTrenchFlexuralForces(omittedBothGrid, threeThermal, threePlates, threeCrust,
                                                 threeStratigraphies, standardGravity, distributedOmittedBoth);

    // Case B: interior edge 1 omitted from ONE incidence row (present on row 1, missing on row 2).
    sphere::VoronoiSphereGrid omittedOneGrid = threeCellGrid;
    omittedOneGrid.cellPolygonVertexCounts = {1U, 2U, 0U};
    omittedOneGrid.cellIncidentEdgeIndices = {{{0U}}, {{0U, 1U}}, {{0U}}};
    omittedOneGrid.cellIncidentEdgeSigns = {{{1}}, {{-1, 1}}, {{0}}};
    std::vector<double> distributedOmittedOne;
    const bool omittedOneSucceeded =
        distributeSubductionTrenchFlexuralForces(omittedOneGrid, threeThermal, threePlates, threeCrust,
                                                 threeStratigraphies, standardGravity, distributedOmittedOne);

    // Case C: late failure in distributeSubductionTrenchFlexuralForces leaves caller's sentinel vector untouched.
    const std::vector<double> sentinelForces{123.456, -789.012, 345.678};
    std::vector<double> untouchedAfterNonFiniteLoad = sentinelForces;
    CrustPlanetState nonFiniteLoadCrust = threeCrust;
    nonFiniteLoadCrust.edges[0U].slabPullForcePerMeterNewtons = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedNonFiniteLoad =
        !distributeSubductionTrenchFlexuralForces(threeCellGrid, threeThermal, threePlates, nonFiniteLoadCrust,
                                                  threeStratigraphies, standardGravity, untouchedAfterNonFiniteLoad);
    std::vector<double> untouchedAfterOverflowConductance = sentinelForces;
    sphere::VoronoiSphereGrid overflowConductanceGrid = threeCellGrid;
    overflowConductanceGrid.edges[1U].edgeLengthMeters = 1.0e308;
    overflowConductanceGrid.edges[1U].centerDistanceMeters = 1.0e-100;
    const bool rejectedOverflowConductance = !distributeSubductionTrenchFlexuralForces(
        overflowConductanceGrid, threeThermal, threePlates, threeCrust, threeStratigraphies, standardGravity,
        untouchedAfterOverflowConductance);

    // Case D: exact reciprocal symmetry rejects 1-unit-in-last-place asymmetry (1e5 vs nextafter(1e5,+inf)), while real
    //         CSR 160-edge star (center area = 1e16, 160 unit edges) builds, validates, and solves against analytic
    //         values, and subnormal rescale underflow rejects atomically preserving caller sentinel.
    const double baseConductance = 1.0e5;
    const double perturbedConductance = std::nextafter(baseConductance, std::numeric_limits<double>::infinity());
    CompressedFlexuralGraph oneUnitInLastPlaceAsymmetricGraph{};
    oneUnitInLastPlaceAsymmetricGraph.rowOffsets = {0U, 1U, 2U};
    oneUnitInLastPlaceAsymmetricGraph.neighborCellIndices = {1U, 0U};
    oneUnitInLastPlaceAsymmetricGraph.neighborConductancesSquareMeters = {baseConductance, perturbedConductance};
    oneUnitInLastPlaceAsymmetricGraph.diagonalEntriesSquareMeters = {1.0 + baseConductance, 1.0 + perturbedConductance};
    const std::array<double, 2> unitPairAreas = {1.0, 1.0};
    const std::array<double, 2> unitPairForce = {1.0, 0.0};
    std::array<double, 2> pairSolution = {11.0, -22.0};
    const bool rejectedOneUnitInLastPlaceAsymmetry = !solveFlexuralHelmholtzSystem(
        2U, unitPairAreas.data(), oneUnitInLastPlaceAsymmetricGraph, unitPairForce.data(), pairSolution.data());
    const bool preservedPairSentinel = pairSolution[0U] == 11.0 && pairSolution[1U] == -22.0;

    constexpr std::size_t starLeafCount = 160U;
    constexpr std::size_t starCellCount = starLeafCount + 1U;
    std::vector<double> starAreas(starCellCount, 1.0);
    starAreas[0U] = 1.0e16;
    std::vector<FlexuralConductingEdge> starEdges;
    starEdges.reserve(starLeafCount);
    for (std::uint32_t leafIndex = 1U; leafIndex <= starLeafCount; ++leafIndex) {
        starEdges.push_back({0U, leafIndex, 1.0});
    }
    CompressedFlexuralGraph starGraph{};
    const bool builtStarGraph = buildComponentFlexuralGraph(starCellCount, starAreas, starEdges, starGraph);
    std::vector<double> starRightHandSide(starCellCount, 0.0);
    starRightHandSide[1U] = 1.0;
    std::vector<double> starSolution(starCellCount, 0.0);
    const bool solvedStarGraph = builtStarGraph && !starGraph.useSixTapStencil &&
                                 solveFlexuralHelmholtzSystem(starCellCount, starAreas.data(), starGraph,
                                                              starRightHandSide.data(), starSolution.data());
    const double expectedStarCenter = 0.5 / (1.0e16 + 0.5 * static_cast<double>(starLeafCount));
    const double expectedStarLeaf = 0.5 * (1.0 + expectedStarCenter);

    // Subnormal rescale underflow: [3/7, 2/7, 2/7] * denorm_min rounds all 3 cells to 0 -> rejected atomically.
    sphere::VoronoiSphereGrid subnormalGrid = disconnectedGrid;
    subnormalGrid.edges = {makeMeshEdge(0U, 1U, 1.0, 1.0), makeMeshEdge(1U, 2U, 2.0 * unitEdgeMeters, unitEdgeMeters),
                           makeMeshEdge(1U, 3U, 2.0 * unitEdgeMeters, unitEdgeMeters)};
    std::vector<tectonicPlates::TectonicPlateCellState> subnormalPlates(4U);
    subnormalPlates[0U].plateIdentifier = 2U;
    subnormalPlates[1U].plateIdentifier = 1U;
    subnormalPlates[2U].plateIdentifier = 1U;
    subnormalPlates[3U].plateIdentifier = 1U;
    CrustPlanetState subnormalCrust{
        .cells = std::vector<CrustCellState>(4U, matureBasalt),
        .edges = {{CrustBoundaryRole::OceanicSubduction, 1, 0, std::numeric_limits<double>::denorm_min()},
                  {CrustBoundaryRole::Interior, 0, 0, 0.0},
                  {CrustBoundaryRole::Interior, 0, 0, 0.0}}};
    std::vector<double> untouchedAfterSubnormalRescale = sentinelForces;
    const bool rejectedSubnormalRescale = !distributeSubductionTrenchFlexuralForces(
        subnormalGrid, disconnectedThermal, subnormalPlates, subnormalCrust, disconnectedStratigraphies,
        standardGravity, untouchedAfterSubnormalRescale);

    const double expectedTwoThirds = (2.0 / 3.0) * totalThreeCellLoad;
    const double expectedOneThird = (1.0 / 3.0) * totalThreeCellLoad;
    requireSimulationCondition(
        failureCount,
        omittedBothSucceeded && distributedOmittedBoth.size() == 3U && omittedOneSucceeded &&
            distributedOmittedOne.size() == 3U &&
            isWithinTolerance(distributedOmittedBoth[1U], expectedTwoThirds, 1.0e-11 * expectedTwoThirds) &&
            isWithinTolerance(distributedOmittedBoth[2U], expectedOneThird, 1.0e-11 * expectedOneThird) &&
            isWithinTolerance(distributedOmittedOne[1U], expectedTwoThirds, 1.0e-11 * expectedTwoThirds) &&
            isWithinTolerance(distributedOmittedOne[2U], expectedOneThird, 1.0e-11 * expectedOneThird) &&
            rejectedNonFiniteLoad && untouchedAfterNonFiniteLoad == sentinelForces && rejectedOverflowConductance &&
            untouchedAfterOverflowConductance == sentinelForces && rejectedOneUnitInLastPlaceAsymmetry &&
            preservedPairSentinel && solvedStarGraph &&
            isWithinTolerance(starSolution[0U], expectedStarCenter, 1.0e-12 * expectedStarCenter) &&
            isWithinTolerance(starSolution[1U], expectedStarLeaf, 1.0e-12 * expectedStarLeaf) &&
            rejectedSubnormalRescale && untouchedAfterSubnormalRescale == sentinelForces,
        "Single validated edge graph ignores corrupted incidence tables, enforces exact reciprocity, validates real "
        "160-edge CSR stars, and rejects subnormal rescale underflow atomically");
}

} // namespace derivean::simulation::test
