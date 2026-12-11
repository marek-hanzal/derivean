#pragma once

#include "PlanetaryIsostasyPlateIsolationUnitTests.hpp"

#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <tuple>
#include <vector>

namespace derivean::simulation::test {

inline void verifyTrenchFlexureResolutionContinuityAndSphericalSweeps(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double standardGravity = gravity::standardGravityMetersPerSecondSquared;
    constexpr double referenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    constexpr double edgeLength = 100'000.0;
    constexpr double slabPull = 6.0e12;
    constexpr double verticalLoad = subductionTrenchFlexuralLoadMultiplier * slabPull;
    constexpr double expectedForceNewtons = -(verticalLoad * edgeLength);
    constexpr double expectedPlanarVolume = expectedForceNewtons / (referenceDensity * standardGravity);

    const secularThermal::SecularThermalCellState matureThermal{.mantlePotentialTemperatureKelvin = 1'600.0,
                                                                .surfaceTemperatureKelvin = 288.0};
    const CrustCellState matureCrust = makeIsostasyBasaltTestCell(100.0e6, 500.0);
    const auto stratigraphy = evaluateCrustColumnStratigraphy(matureCrust, 1'600.0, 288.0, 0.0, standardGravity);
    const double elasticMeters =
        computeEffectiveElasticLithosphereThicknessMeters(288.0, 1'600.0, stratigraphy.totalLithosphereThicknessMeters);
    const double flexuralMeters = computeTrenchFlexuralParameterMeters(elasticMeters, standardGravity, 0.0);

    // 1. Full-incidence multi-ring 1D strip sweep (populating cellPolygonVertexCounts/IncidentEdgeIndices/Signs so the
    //    6-tap SCVT path and former 70 km binary-switch branch geometry are exercised directly) across 69.999 km,
    //    70.001 km, 10 km, and fine 250 m resolution (also verifying scaled CG iteration cap on dx = 250 m).
    const auto evaluateStrip = [&](double cellWidth, double stripLengthMeters) {
        const std::size_t cellCount =
            std::max<std::size_t>(3U, static_cast<std::size_t>(std::ceil(stripLengthMeters / cellWidth))) + 1U;
        sphere::VoronoiSphereGrid grid{.totalCellCount = static_cast<std::uint32_t>(cellCount),
                                       .totalSurfaceAreaSquareMeters =
                                           static_cast<double>(cellCount) * edgeLength * cellWidth,
                                       .cellAreasSquareMeters = std::vector<double>(cellCount, edgeLength * cellWidth)};
        grid.edges.resize(cellCount - 1U);
        grid.cellPolygonVertexCounts.assign(cellCount, 0U);
        grid.cellIncidentEdgeIndices.resize(cellCount);
        grid.cellIncidentEdgeSigns.resize(cellCount);
        for (std::size_t edgeIndex = 0U; edgeIndex + 1U < cellCount; ++edgeIndex) {
            const auto firstIndex = static_cast<std::uint32_t>(edgeIndex);
            const auto secondIndex = static_cast<std::uint32_t>(edgeIndex + 1U);
            grid.edges[edgeIndex] = {.firstCellIndex = firstIndex,
                                     .secondCellIndex = secondIndex,
                                     .edgeLengthMeters = edgeLength,
                                     .centerDistanceMeters = cellWidth};
            const std::uint8_t firstSlot = grid.cellPolygonVertexCounts[firstIndex]++;
            grid.cellIncidentEdgeIndices[firstIndex][firstSlot] = static_cast<std::uint32_t>(edgeIndex);
            grid.cellIncidentEdgeSigns[firstIndex][firstSlot] = 1;
            const std::uint8_t secondSlot = grid.cellPolygonVertexCounts[secondIndex]++;
            grid.cellIncidentEdgeIndices[secondIndex][secondSlot] = static_cast<std::uint32_t>(edgeIndex);
            grid.cellIncidentEdgeSigns[secondIndex][secondSlot] = -1;
        }
        const std::vector<secularThermal::SecularThermalCellState> thermal(cellCount, matureThermal);
        std::vector<tectonicPlates::TectonicPlateCellState> plateCells(cellCount);
        plateCells[0U].plateIdentifier = 2U;
        for (std::size_t cellIndex = 1U; cellIndex < cellCount; ++cellIndex) {
            plateCells[cellIndex].plateIdentifier = 1U;
        }
        CrustPlanetState crust{.cells = std::vector<CrustCellState>(cellCount, matureCrust),
                               .edges = std::vector<CrustEdgeState>(cellCount - 1U)};
        crust.edges[0U] = {CrustBoundaryRole::OceanicSubduction, 1, 0, slabPull};
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(grid);
        const bool succeeded = advancePlanetaryIsostasyPlanetState(grid, thermal, plateCells, crust, 1'600.0,
                                                                   standardGravity, true, true, 1.0e15, state);
        double integratedVolume = 0.0;
        for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            integratedVolume += grid.cellAreasSquareMeters[cellIndex] * state.cells[cellIndex].trenchFlexureMeters;
        }
        const bool invariants =
            succeeded && state.cells[0U].trenchFlexureMeters == 0.0 &&
            isWithinTolerance(integratedVolume, expectedPlanarVolume, 1.0e-11 * std::abs(expectedPlanarVolume)) &&
            std::abs(state.meanElevationMeters) < 1.0e-11;
        return std::tuple{invariants, state.cells[1U].trenchFlexureMeters,
                          cellCount > 8U ? state.cells[8U].trenchFlexureMeters : 0.0};
    };
    const auto [belowValid, belowDepth, belowRingEight] = evaluateStrip(69'999.0, 1'200'000.0);
    const auto [aboveValid, aboveDepth, aboveRingEight] = evaluateStrip(70'001.0, 1'200'000.0);
    const auto [fineValid, fineDepth, fineRingEight] = evaluateStrip(10'000.0, 1'200'000.0);
    const auto [ultraFineValid, ultraFineDepth, ultraFineRingEight] = evaluateStrip(250.0, 600'000.0);
    const double helmholtzTenKilometerAverage = -(verticalLoad / (referenceDensity * standardGravity * 10'000.0)) *
                                                (1.0 - std::exp(-10'000.0 / flexuralMeters));
    const double helmholtzContinuumPeak = -verticalLoad / (referenceDensity * standardGravity * flexuralMeters);
    requireSimulationCondition(
        failureCount,
        belowValid && aboveValid && fineValid && ultraFineValid && belowRingEight < 0.0 && aboveRingEight < 0.0 &&
            isWithinTolerance(belowDepth, aboveDepth, 1.0e-4 * std::max(1.0, std::abs(aboveDepth))) &&
            isWithinTolerance(fineDepth, helmholtzTenKilometerAverage, 0.01 * std::abs(helmholtzTenKilometerAverage)) &&
            fineDepth > helmholtzContinuumPeak && fineRingEight < -1'000.0 &&
            isWithinTolerance(ultraFineDepth, helmholtzContinuumPeak, 0.01 * std::abs(helmholtzContinuumPeak)) &&
            ultraFineRingEight < 0.0,
        "Full-incidence Helmholtz surrogate eliminates the 70 km switch, conserves Winkler volume without cap loss, "
        "and converges smoothly through dx = 250 m");

    // 2. Real SCVT L=4 and L=5 spherical equatorial arcs with self-consistent thin-shell stiffness k_i.
    bool sphericalSweepPassed = true;
    for (std::uint32_t level = 4U; level <= 5U; ++level) {
        const auto grid =
            sphere::buildVoronoiSphereGridForSubdivisionLevel(level, secularThermal::planetReferenceRadiusMeters);
        const std::vector<secularThermal::SecularThermalCellState> thermal(grid.totalCellCount, matureThermal);
        std::vector<tectonicPlates::TectonicPlateCellState> plateCells;
        CrustPlanetState crust{.cells = std::vector<CrustCellState>(grid.totalCellCount, matureCrust)};
        const double expectedSphericalForce = configureEquatorialSubductionArc(grid, slabPull, plateCells, crust);
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(grid);
        sphericalSweepPassed &= advancePlanetaryIsostasyPlanetState(grid, thermal, plateCells, crust, 1'600.0,
                                                                    standardGravity, true, true, 1.0e15, state);
        for (std::size_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const double flexure = state.cells[cellIndex].trenchFlexureMeters;
            sphericalSweepPassed &=
                flexure <= 0.0 && (grid.cellDirections[cellIndex].coordinateZ < 0.0 || flexure == 0.0);
        }
        const double integratedForce = integrateRestoringForceNewtons(grid, thermal, crust, state, standardGravity);
        sphericalSweepPassed &=
            isWithinTolerance(integratedForce, expectedSphericalForce, 1.0e-11 * std::abs(expectedSphericalForce)) &&
            std::abs(state.meanElevationMeters) < 1.0e-11;
    }
    requireSimulationCondition(
        failureCount, sphericalSweepPassed,
        "Real SCVT L=4 and L=5 subduction arcs conserve exact thin-shell vertical force, zero-mean datum, and plate "
        "isolation");
}

} // namespace derivean::simulation::test
