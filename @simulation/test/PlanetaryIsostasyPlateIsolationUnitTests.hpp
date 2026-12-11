#pragma once

#include "SecularThermalTestSupport.hpp"
#include "SimulationTestSupport.hpp"

#include "crust-evolution/fn/EvaluateCrustBoundaries.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planetary-isostasy/fn/AdvancePlanetaryIsostasy.hpp"
#include "planetary-isostasy/fn/EvaluateColumnIsostasy.hpp"
#include "planetary-isostasy/fn/EvaluateTrenchFlexuralDistribution.hpp"
#include "planetary-isostasy/fn/SummarizePlanetaryIsostasy.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/fn/ClassifyPlateBoundaries.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <unordered_map>
#include <vector>

namespace derivean::simulation::test {

inline bool isWithinTolerance(double first, double second, double tolerance) noexcept {
    return std::abs(first - second) < tolerance;
}

inline crustEvolution::CrustCellState makeIsostasyBasaltTestCell(double plateThermalAgeYears,
                                                                 double crustMeanTemperatureKelvin) noexcept {
    crustEvolution::CrustCellState cell{};
    cell.oceanicBasaltMassPerSquareMeter = 7'000.0 * crustEvolution::oceanicBasaltDensityKilogramsPerCubicMeter;
    cell.plateThermalAgeSeconds = plateThermalAgeYears * chronology::secondsPerJulianYear;
    cell.crustMeanTemperatureKelvin = crustMeanTemperatureKelvin;
    crustEvolution::refreshDerivedCrustCellProperties(cell);
    return cell;
}

inline double configureEquatorialSubductionArc(const sphere::VoronoiSphereGrid& grid,
                                               double slabPullForcePerMeterNewtons,
                                               std::vector<tectonicPlates::TectonicPlateCellState>& plateCellsOutput,
                                               crustEvolution::CrustPlanetState& crustStateOutput) {
    plateCellsOutput.assign(grid.totalCellCount, tectonicPlates::TectonicPlateCellState{});
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        plateCellsOutput[cellIndex].plateIdentifier = grid.cellDirections[cellIndex].coordinateZ < 0.0 ? 1U : 2U;
    }
    crustStateOutput.edges.assign(grid.edges.size(), crustEvolution::CrustEdgeState{});
    double expectedVerticalForceNewtons = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
        const auto& meshEdge = grid.edges[edgeIndex];
        const bool firstSouthern = grid.cellDirections[meshEdge.firstCellIndex].coordinateZ < 0.0;
        if (firstSouthern != (grid.cellDirections[meshEdge.secondCellIndex].coordinateZ < 0.0)) {
            crustStateOutput.edges[edgeIndex] = {crustEvolution::CrustBoundaryRole::OceanicSubduction,
                                                 firstSouthern ? std::int8_t{-1} : std::int8_t{1}, 0,
                                                 slabPullForcePerMeterNewtons};
            expectedVerticalForceNewtons -= planetaryIsostasy::subductionTrenchFlexuralLoadMultiplier *
                                            slabPullForcePerMeterNewtons * meshEdge.edgeLengthMeters;
        }
    }
    return expectedVerticalForceNewtons;
}

inline double integrateRestoringForceNewtons(const sphere::VoronoiSphereGrid& grid,
                                             std::span<const secularThermal::SecularThermalCellState> thermalCells,
                                             const crustEvolution::CrustPlanetState& crustState,
                                             const planetaryIsostasy::PlanetaryIsostasyPlanetState& state,
                                             double surfaceGravityMetersPerSecondSquared) {
    using namespace planetaryIsostasy;
    double forceSumNewtons = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto stratigraphy = crustEvolution::evaluateCrustColumnStratigraphy(
            crustState.cells[cellIndex], thermalCells[cellIndex].mantlePotentialTemperatureKelvin,
            thermalCells[cellIndex].surfaceTemperatureKelvin, thermalCells[cellIndex].thermalLithosphereThicknessMeters,
            surfaceGravityMetersPerSecondSquared);
        const double elasticMeters = computeEffectiveElasticLithosphereThicknessMeters(
            thermalCells[cellIndex].surfaceTemperatureKelvin, thermalCells[cellIndex].mantlePotentialTemperatureKelvin,
            stratigraphy.totalLithosphereThicknessMeters);
        const double restoringStiffness = computeFlexuralRestoringStiffnessNewtonsPerCubicMeter(
            elasticMeters, surfaceGravityMetersPerSecondSquared, grid.planetRadiusMeters);
        forceSumNewtons +=
            grid.cellAreasSquareMeters[cellIndex] * restoringStiffness * state.cells[cellIndex].trenchFlexureMeters;
    }
    return forceSumNewtons;
}

inline void verifyUnplatedTrianglePlateIsolationAndAtomicGuards(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    using namespace tectonicPlates;
    constexpr double standardGravity = gravity::standardGravityMetersPerSecondSquared;
    constexpr double planetRadius = secularThermal::planetReferenceRadiusMeters;

    // 1. Real classification pipeline on [17, 0, 23] triangle: cell 1 is unplated (plateIdentifier == 0), edge 0-2 is
    //    convergent OceanicSubduction (plate 17 subducts under plate 23); edges 0-1 and 1-2 classify as Interior.
    //    Flexural load must remain 100% on plate 17 with exact 0.0 m on unplated cell 1 and overriding plate 23.
    const auto normalizeDirection = [](math::Vector3Double vector) {
        return math::normalizeVector(vector);
    };
    const math::Vector3Double directionZero = normalizeDirection({1.0, 0.0, 0.0});
    const math::Vector3Double directionOne = normalizeDirection({0.999, 0.03, 0.03});
    const math::Vector3Double directionTwo = normalizeDirection({0.999, 0.06, 0.0});
    sphere::VoronoiSphereGrid triangleGrid{.totalCellCount = 3U,
                                           .planetRadiusMeters = planetRadius,
                                           .totalSurfaceAreaSquareMeters = 3.0e10,
                                           .cellDirections = {directionZero, directionOne, directionTwo},
                                           .cellAreasSquareMeters = {1.0e10, 1.0e10, 1.0e10}};
    const auto makeTriangleEdge = [&](std::uint32_t firstIndex, std::uint32_t secondIndex) {
        const auto midpoint = normalizeDirection(
            math::addVectors(triangleGrid.cellDirections[firstIndex], triangleGrid.cellDirections[secondIndex]));
        return sphere::VoronoiSphereEdge{.firstCellIndex = firstIndex,
                                         .secondCellIndex = secondIndex,
                                         .edgeLengthMeters = 100'000.0,
                                         .centerDistanceMeters = 100'000.0,
                                         .midpointDirection = midpoint};
    };
    triangleGrid.edges = {makeTriangleEdge(0U, 1U), makeTriangleEdge(1U, 2U), makeTriangleEdge(0U, 2U)};
    triangleGrid.cellPolygonVertexCounts = {2U, 2U, 2U};
    triangleGrid.cellIncidentEdgeIndices = {{{0U, 2U}}, {{0U, 1U}}, {{1U, 2U}}};
    triangleGrid.cellIncidentEdgeSigns = {{{1, 1}}, {{-1, 1}}, {{-1, -1}}};

    const secularThermal::SecularThermalCellState coolOceanThermal{.mantlePotentialTemperatureKelvin = 1'600.0,
                                                                   .surfaceTemperatureKelvin = 288.0};
    const std::vector<secularThermal::SecularThermalCellState> triangleThermal(3U, coolOceanThermal);
    TectonicPlatePlanetState plateState{};
    plateState.cells.resize(3U);
    plateState.cells[0U].plateIdentifier = 17U;
    plateState.cells[1U].plateIdentifier = 0U;
    plateState.cells[2U].plateIdentifier = 23U;
    plateState.edges.resize(3U);
    plateState.plates.resize(2U);
    plateState.plates[0U].plateIdentifier = 17U;
    plateState.plates[0U].eulerPoleAngularVelocityRadiansPerSecond = {0.0, 0.0, 1.0e-15};
    plateState.plates[1U].plateIdentifier = 23U;
    plateState.plates[1U].eulerPoleAngularVelocityRadiansPerSecond = {0.0, 0.0, -1.0e-15};
    const std::unordered_map<std::uint32_t, std::size_t> plateSlots{{17U, 0U}, {23U, 1U}};
    classifyTectonicPlateBoundaries(triangleGrid, plateSlots, plateState);

    CrustPlanetState triangleCrust{.cells = {makeIsostasyBasaltTestCell(100.0e6, 500.0),
                                             makeIsostasyBasaltTestCell(100.0e6, 500.0),
                                             makeIsostasyBasaltTestCell(20.0e6, 700.0)},
                                   .edges = std::vector<CrustEdgeState>(3U)};
    evaluateCrustBoundaryRolesAndSlabPull(triangleGrid, triangleThermal, plateState, standardGravity, true,
                                          triangleCrust);
    PlanetaryIsostasyPlanetState triangleIsostasy = initializePlanetaryIsostasyState(triangleGrid);
    const bool triangleStepSucceeded =
        advancePlanetaryIsostasyPlanetState(triangleGrid, triangleThermal, plateState.cells, triangleCrust, 1'600.0,
                                            standardGravity, true, true, 1.0e15, triangleIsostasy);
    const double expectedTriangleForceNewtons =
        -subductionTrenchFlexuralLoadMultiplier * triangleCrust.edges[2U].slabPullForcePerMeterNewtons * 100'000.0;
    const double integratedTriangleForceNewtons =
        integrateRestoringForceNewtons(triangleGrid, triangleThermal, triangleCrust, triangleIsostasy, standardGravity);
    const bool rejectedEmptyPlateSpan =
        !advancePlanetaryIsostasyPlanetState(triangleGrid, triangleThermal, {}, triangleCrust, 1'600.0, standardGravity,
                                             true, true, 1.0e15, triangleIsostasy);
    requireSimulationCondition(
        failureCount,
        triangleStepSucceeded && rejectedEmptyPlateSpan &&
            triangleCrust.edges[0U].boundaryRole == CrustBoundaryRole::Interior &&
            triangleCrust.edges[1U].boundaryRole == CrustBoundaryRole::Interior &&
            triangleCrust.edges[2U].boundaryRole == CrustBoundaryRole::OceanicSubduction &&
            triangleCrust.edges[2U].subductingSide == -1 &&
            triangleCrust.edges[2U].slabPullForcePerMeterNewtons > 0.0 &&
            triangleIsostasy.cells[0U].trenchFlexureMeters < -500.0 &&
            triangleIsostasy.cells[1U].trenchFlexureMeters == 0.0 &&
            triangleIsostasy.cells[2U].trenchFlexureMeters == 0.0 &&
            isWithinTolerance(integratedTriangleForceNewtons, expectedTriangleForceNewtons,
                              1.0e-11 * std::abs(expectedTriangleForceNewtons)),
        "Authoritative plateIdentifier filtering prevents unplated [17,0,23] triangle leakage and rejects empty "
        "plate spans");

    // 2. Late-cell/edge NaN atomic rejection, disabled-isostasy freeze, and non-uniform hypsometry weights.
    const PlanetaryIsostasyPlanetState snapshotBeforeRejection = triangleIsostasy;
    auto poisonedThermal = triangleThermal;
    poisonedThermal[2U].mantleMeltFraction = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedBadCell =
        !advancePlanetaryIsostasyPlanetState(triangleGrid, poisonedThermal, plateState.cells, triangleCrust, 1'600.0,
                                             standardGravity, true, true, 1.0e12, triangleIsostasy);
    const bool unchangedAfterCellRejection =
        arePlanetaryIsostasyStatesBitIdentical(triangleIsostasy, snapshotBeforeRejection);
    auto poisonedCrust = triangleCrust;
    poisonedCrust.edges[2U].slabPullForcePerMeterNewtons = std::numeric_limits<double>::quiet_NaN();
    const bool rejectedBadEdge =
        !advancePlanetaryIsostasyPlanetState(triangleGrid, triangleThermal, plateState.cells, poisonedCrust, 1'600.0,
                                             standardGravity, true, true, 1.0e12, triangleIsostasy);
    const bool unchangedAfterEdgeRejection =
        arePlanetaryIsostasyStatesBitIdentical(triangleIsostasy, snapshotBeforeRejection);
    auto mismatchedEdgeCrust = triangleCrust;
    mismatchedEdgeCrust.edges.resize(1U);
    const bool rejectedMismatchedEdgeCount =
        !advancePlanetaryIsostasyPlanetState(triangleGrid, triangleThermal, plateState.cells, mismatchedEdgeCrust,
                                             1'600.0, standardGravity, true, true, 1.0e12, triangleIsostasy);
    const bool unchangedAfterMismatchedEdgeCount =
        arePlanetaryIsostasyStatesBitIdentical(triangleIsostasy, snapshotBeforeRejection);
    PlanetaryIsostasyPlanetState frozenState = triangleIsostasy;
    const bool disabledFreezeSucceeded =
        advancePlanetaryIsostasyPlanetState(triangleGrid, triangleThermal, plateState.cells, triangleCrust, 1'600.0,
                                            standardGravity, true, false, 1.0e15, frozenState);

    sphere::VoronoiSphereGrid unevenGrid{.totalCellCount = 3U,
                                         .totalSurfaceAreaSquareMeters = 1.0e12,
                                         .cellAreasSquareMeters = {5.0e11, 2.0e11, 3.0e11}};
    PlanetaryIsostasyPlanetState unevenState = initializePlanetaryIsostasyState(unevenGrid);
    unevenState.cells[0U].surfaceElevationMeters = -2'500.0;
    unevenState.cells[1U].surfaceElevationMeters = 500.0;
    unevenState.cells[2U].surfaceElevationMeters = 3'500.0;
    CrustPlanetState unevenCrust{.cells = std::vector<CrustCellState>(3U)};
    unevenCrust.cells[2U].continentalFelsicMassPerSquareMeter =
        35'000.0 * continentalFelsicDensityKilogramsPerCubicMeter;
    refreshDerivedCrustCellProperties(unevenCrust.cells[2U]);
    summarizePlanetaryIsostasyState(unevenGrid, unevenCrust, unevenState);
    requireSimulationCondition(
        failureCount,
        rejectedBadCell && unchangedAfterCellRejection && rejectedBadEdge && unchangedAfterEdgeRejection &&
            rejectedMismatchedEdgeCount && unchangedAfterMismatchedEdgeCount && disabledFreezeSucceeded &&
            frozenState.cells[0U].surfaceElevationMeters == triangleIsostasy.cells[0U].surfaceElevationMeters &&
            frozenState.cells[0U].isostaticAdjustmentRateMetersPerSecond == 0.0 &&
            isWithinTolerance(unevenState.hypsometricAreaFractions[5U], 0.50, 1.0e-12) &&
            isWithinTolerance(unevenState.hypsometricAreaFractions[8U], 0.20, 1.0e-12) &&
            isWithinTolerance(unevenState.hypsometricAreaFractions[11U], 0.30, 1.0e-12) &&
            unevenState.oceanicModalElevationMeters == -2'500.0 &&
            unevenState.continentalModalElevationMeters == 3'500.0 &&
            unevenState.hypsometricBimodalitySeparationMeters == 6'000.0,
        "Standalone isostasy rejects late NaN cells/edges atomically, freezes relief when disabled, and weights "
        "non-uniform hypsometry exactly");
}

} // namespace derivean::simulation::test
