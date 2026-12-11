#pragma once

#include "PlanetaryIsostasyPlateIsolationUnitTests.hpp"

#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::test {

inline void verifyLowGravitySphericalSubductionAndUncenteredDatum(int& failureCount) {
    using namespace crustEvolution;
    using namespace planetaryIsostasy;
    constexpr double standardGravity = gravity::standardGravityMetersPerSecondSquared;
    constexpr double planetRadius = secularThermal::planetReferenceRadiusMeters;
    constexpr double belowGravity = 9.999999e-7;
    constexpr double aboveGravity = 1.000001e-6;
    constexpr double tinyGravity = 1.0e-12;

    // 1. Spherical L=1 subduction arc across g = 0, 1e-300, 1e-180, 1e-170, 1e-6 +/- 1e-12, g_n (both gravity-scaled
    //    production slab pull AND fixed external load through g = 0 via continuous spherical membrane stiffness).
    const auto grid = sphere::buildVoronoiSphereGridForSubdivisionLevel(1U, planetRadius);
    const std::size_t cellCount = grid.totalCellCount;
    const secularThermal::SecularThermalCellState plumeThermal{.mantlePotentialTemperatureKelvin = 1'640.0,
                                                               .surfaceTemperatureKelvin = 288.0};
    const std::vector<secularThermal::SecularThermalCellState> thermal(cellCount, plumeThermal);
    const CrustCellState matureBasalt = makeIsostasyBasaltTestCell(100.0e6, 500.0);
    const double slabBuoyancy = computeSubductedSlabBuoyancyKilogramsPerSquareMeter(matureBasalt, 1'600.0, 288.0);
    const auto runSphericalAtGravity = [&](double gravity, double overrideForcePerMeter) {
        const double forcePerMeter = overrideForcePerMeter >= 0.0
                                         ? overrideForcePerMeter
                                         : computeSlabPullForcePerMeterNewtons(slabBuoyancy, gravity);
        std::vector<tectonicPlates::TectonicPlateCellState> plateCells;
        CrustPlanetState crust{.cells = std::vector<CrustCellState>(cellCount, matureBasalt)};
        const double expectedForce = configureEquatorialSubductionArc(grid, forcePerMeter, plateCells, crust);
        PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(grid);
        const bool succeeded = advancePlanetaryIsostasyPlanetState(
            grid, thermal, plateCells, crust, 1'600.0, gravity, true, true, isostaticRelaxationTimescaleSeconds, state);
        double deepestTrench = 0.0;
        for (const auto& cell : state.cells) {
            deepestTrench = std::min(deepestTrench, cell.trenchFlexureMeters);
        }
        const double integratedForce = integrateRestoringForceNewtons(grid, thermal, crust, state, gravity);
        const bool forceConserved =
            expectedForce == 0.0 ? (deepestTrench == 0.0)
                                 : isWithinTolerance(integratedForce, expectedForce, 1.0e-11 * std::abs(expectedForce));
        return std::tuple{succeeded && forceConserved && std::abs(state.meanElevationMeters) < 1.0e-11, deepestTrench,
                          state.cells[0U].equilibriumElevationMeters, state.cells[0U].surfaceElevationMeters};
    };

    const auto [atZeroValid, atZeroTrench, atZeroEquilibrium, atZeroSurface] = runSphericalAtGravity(0.0, -1.0);
    const auto [atExtremeLowValid, atExtremeLowTrench, atExtremeLowEquilibrium, atExtremeLowSurface] =
        runSphericalAtGravity(1.0e-300, -1.0);
    const auto [atBand180Valid, atBand180Trench, atBand180Equilibrium, atBand180Surface] =
        runSphericalAtGravity(1.0e-180, -1.0);
    const auto [atBand170Valid, atBand170Trench, atBand170Equilibrium, atBand170Surface] =
        runSphericalAtGravity(1.0e-170, -1.0);
    const auto [atBelowValid, atBelowTrench, atBelowEquilibrium, atBelowSurface] =
        runSphericalAtGravity(belowGravity, -1.0);
    const auto [atAboveValid, atAboveTrench, atAboveEquilibrium, atAboveSurface] =
        runSphericalAtGravity(aboveGravity, -1.0);
    const auto [atEarthValid, atEarthTrench, atEarthEquilibrium, atEarthSurface] =
        runSphericalAtGravity(standardGravity, -1.0);
    const auto [fixedAtZeroValid, fixedAtZeroTrench, fixedAtZeroEquilibrium, fixedAtZeroSurface] =
        runSphericalAtGravity(0.0, 1.0e12);
    const auto [fixedAtTinyValid, fixedAtTinyTrench, fixedAtTinyEquilibrium, fixedAtTinySurface] =
        runSphericalAtGravity(tinyGravity, 1.0e12);
    const auto [fixedAtExtremeValid, fixedAtExtremeTrench, fixedAtExtremeEquilibrium, fixedAtExtremeSurface] =
        runSphericalAtGravity(1.0e-300, 1.0e12);

    // Unsupported static load (planar R=0 molten Te=0 -> k_i=0 at g=0, and subnormal-g overflow) rejects atomically.
    sphere::VoronoiSphereGrid planarTwoCellGrid{.totalCellCount = 2U,
                                                .totalSurfaceAreaSquareMeters = 2.0e11,
                                                .cellAreasSquareMeters = {1.0e11, 1.0e11},
                                                .edges = {{.firstCellIndex = 0U,
                                                           .secondCellIndex = 1U,
                                                           .edgeLengthMeters = 100'000.0,
                                                           .centerDistanceMeters = 100'000.0}}};
    const std::vector<secularThermal::SecularThermalCellState> moltenThermal(
        2U, {.mantlePotentialTemperatureKelvin = 1'600.0, .surfaceTemperatureKelvin = 1'600.0});
    std::vector<tectonicPlates::TectonicPlateCellState> planarPlates(2U);
    planarPlates[0U].plateIdentifier = 1U;
    planarPlates[1U].plateIdentifier = 2U;
    CrustPlanetState planarCrust{.cells = {matureBasalt, matureBasalt},
                                 .edges = {{CrustBoundaryRole::OceanicSubduction, -1, 0, 1.0e12}}};
    PlanetaryIsostasyPlanetState planarState = initializePlanetaryIsostasyState(planarTwoCellGrid);
    planarState.cells[0U].surfaceElevationMeters = 123.0;
    planarState.cells[1U].surfaceElevationMeters = -123.0;
    const PlanetaryIsostasyPlanetState planarSnapshot = planarState;
    const bool rejectedPlanarZeroGravity =
        !advancePlanetaryIsostasyPlanetState(planarTwoCellGrid, moltenThermal, planarPlates, planarCrust, 1'600.0, 0.0,
                                             true, true, isostaticRelaxationTimescaleSeconds, planarState);
    const bool rejectedPlanarSubnormal = !advancePlanetaryIsostasyPlanetState(
        planarTwoCellGrid, moltenThermal, planarPlates, planarCrust, 1'600.0, std::numeric_limits<double>::denorm_min(),
        true, true, isostaticRelaxationTimescaleSeconds, planarState);
    const bool planarUnchangedAfterRejection = arePlanetaryIsostasyStatesBitIdentical(planarState, planarSnapshot);

    requireSimulationCondition(
        failureCount,
        atZeroValid && atExtremeLowValid && atBand180Valid && atBand170Valid && atBelowValid && atAboveValid &&
            atEarthValid && fixedAtZeroValid && fixedAtTinyValid && fixedAtExtremeValid && atZeroTrench == 0.0 &&
            atZeroSurface == 0.0 && std::abs(atExtremeLowTrench) < 1.0e-200 && std::abs(atBand180Trench) < 1.0e-100 &&
            std::abs(atBand170Trench) < 1.0e-100 &&
            isWithinTolerance(atZeroEquilibrium, atExtremeLowEquilibrium, 1e-9) &&
            isWithinTolerance(atBand180Equilibrium, atBand170Equilibrium, 1.0e-9) &&
            std::abs(atExtremeLowSurface) < 1.0e-100 && std::abs(atBand180Surface) < 1.0e-100 &&
            std::abs(atBand170Surface) < 1.0e-100 && atEarthTrench < -100.0 && std::isfinite(atEarthEquilibrium) &&
            std::abs(atBelowTrench) < std::abs(atEarthTrench) * 1.0e-3 &&
            isWithinTolerance(atBelowTrench, atAboveTrench, 1.0e-5 * std::max(1.0e-9, std::abs(atAboveTrench))) &&
            isWithinTolerance(atBelowEquilibrium, atAboveEquilibrium,
                              1.0e-5 * std::max(1.0e-9, std::abs(atAboveEquilibrium))) &&
            isWithinTolerance(atBelowSurface, atAboveSurface, 1.0e-9) && std::isfinite(atEarthSurface) &&
            fixedAtZeroTrench < -100.0 &&
            isWithinTolerance(fixedAtZeroTrench, fixedAtTinyTrench, 1.0e-8 * std::abs(fixedAtZeroTrench)) &&
            isWithinTolerance(fixedAtZeroTrench, fixedAtExtremeTrench, 1.0e-11 * std::abs(fixedAtZeroTrench)) &&
            isWithinTolerance(fixedAtZeroEquilibrium, fixedAtTinyEquilibrium,
                              1.0e-8 * std::max(1.0, std::abs(fixedAtZeroEquilibrium))) &&
            isWithinTolerance(fixedAtZeroEquilibrium, fixedAtExtremeEquilibrium,
                              1.0e-11 * std::max(1.0, std::abs(fixedAtZeroEquilibrium))) &&
            fixedAtZeroSurface == 0.0 && std::abs(fixedAtTinySurface) < 1.0e-4 &&
            std::abs(fixedAtExtremeSurface) < 1.0e-100 && rejectedPlanarZeroGravity && rejectedPlanarSubnormal &&
            planarUnchangedAfterRejection,
        "Spherical subduction stays continuous through g=0 for both gravity-scaled and fixed membrane loads while "
        "atomically rejecting unsupported k_i=0 static loads");

    // 2. Unified thin-shell datum AND equilibrium continuity across g = 0 and g -> 0+ for BOTH uncentered [160, 80] m
    //    (1:3 areas) and pre-centered [60, -20] m inputs, plus gravity-scaled relaxation timescale invariants.
    sphere::VoronoiSphereGrid unevenTwoCellGrid{
        .totalCellCount = 2U, .totalSurfaceAreaSquareMeters = 4.0e11, .cellAreasSquareMeters = {1.0e11, 3.0e11}};
    const std::vector<secularThermal::SecularThermalCellState> flatThermal(
        2U, {.mantlePotentialTemperatureKelvin = 1'600.0, .surfaceTemperatureKelvin = 1'600.0});
    const std::vector<tectonicPlates::TectonicPlateCellState> twoPlates(2U);
    const CrustPlanetState flatCrust{.cells = {makeIsostasyBasaltTestCell(0.0, 1'600.0), CrustCellState{}}};
    bool datumContinuityPassed = true;
    for (const auto initialPair : {std::pair{160.0, 80.0}, std::pair{60.0, -20.0}}) {
        const auto runDatumStep = [&](double gravity) {
            PlanetaryIsostasyPlanetState state = initializePlanetaryIsostasyState(unevenTwoCellGrid);
            state.cells[0U].surfaceElevationMeters = initialPair.first;
            state.cells[1U].surfaceElevationMeters = initialPair.second;
            const bool succeeded =
                advancePlanetaryIsostasyPlanetState(unevenTwoCellGrid, flatThermal, twoPlates, flatCrust, 1'600.0,
                                                    gravity, true, true, isostaticRelaxationTimescaleSeconds, state);
            return std::pair{succeeded, state};
        };
        const auto [atZeroSucceeded, atZero] = runDatumStep(0.0);
        const auto [atTinySucceeded, atTiny] = runDatumStep(tinyGravity);
        const auto [belowSucceeded, belowState] = runDatumStep(belowGravity);
        const auto [aboveSucceeded, aboveState] = runDatumStep(aboveGravity);
        datumContinuityPassed &=
            atZeroSucceeded && atTinySucceeded && belowSucceeded && aboveSucceeded &&
            isWithinTolerance(atZero.cells[0U].surfaceElevationMeters, 60.0, 1.0e-12) &&
            isWithinTolerance(atZero.cells[1U].surfaceElevationMeters, -20.0, 1.0e-12) &&
            isWithinTolerance(atZero.cells[0U].equilibriumElevationMeters, atTiny.cells[0U].equilibriumElevationMeters,
                              1.0e-9) &&
            isWithinTolerance(atZero.cells[1U].equilibriumElevationMeters, atTiny.cells[1U].equilibriumElevationMeters,
                              1.0e-9) &&
            atZero.cells[0U].equilibriumElevationMeters > 500.0 &&
            atZero.cells[1U].equilibriumElevationMeters < -150.0 &&
            atZero.cells[0U].isostaticAdjustmentRateMetersPerSecond == 0.0 &&
            std::abs(atZero.meanElevationMeters) < 1.0e-11 &&
            isWithinTolerance(atTiny.cells[0U].surfaceElevationMeters, 60.0, 1.0e-6) &&
            isWithinTolerance(belowState.cells[0U].surfaceElevationMeters, aboveState.cells[0U].surfaceElevationMeters,
                              1.0e-9) &&
            isWithinTolerance(belowState.cells[0U].equilibriumElevationMeters,
                              aboveState.cells[0U].equilibriumElevationMeters, 1.0e-9) &&
            isWithinTolerance(belowState.cells[0U].isostaticAdjustmentRateMetersPerSecond,
                              aboveState.cells[0U].isostaticAdjustmentRateMetersPerSecond, 1.0e-18) &&
            std::abs(belowState.meanElevationMeters) < 1.0e-11;
    }
    // One-sided rate continuity on non-dyadic 1:2 areas [1, 2] m^2, [160, 80] m, dt = 1e-12 s across g = 0, 1e-100,
    // 1e-12: rounding drift in mean elevation must never inject an artificial datum-shift rate jump as g -> 0+.
    sphere::VoronoiSphereGrid oneToTwoGrid{
        .totalCellCount = 2U, .totalSurfaceAreaSquareMeters = 3.0, .cellAreasSquareMeters = {1.0, 2.0}};
    bool oneToTwoRateContinuous = true;
    for (const double probeGravity : {0.0, 1.0e-100, tinyGravity}) {
        PlanetaryIsostasyPlanetState oneToTwoState = initializePlanetaryIsostasyState(oneToTwoGrid);
        oneToTwoState.cells[0U].surfaceElevationMeters = 160.0;
        oneToTwoState.cells[1U].surfaceElevationMeters = 80.0;
        const bool succeeded = advancePlanetaryIsostasyPlanetState(
            oneToTwoGrid, flatThermal, twoPlates, flatCrust, 1'600.0, probeGravity, true, true, 1.0e-12, oneToTwoState);
        oneToTwoRateContinuous &=
            succeeded && std::abs(oneToTwoState.meanElevationMeters) < 1.0e-11 &&
            std::abs(oneToTwoState.cells[0U].isostaticAdjustmentRateMetersPerSecond) < 1.0e-15 &&
            std::abs(oneToTwoState.cells[1U].isostaticAdjustmentRateMetersPerSecond) < 1.0e-15 &&
            (probeGravity != 0.0 || (oneToTwoState.cells[0U].isostaticAdjustmentRateMetersPerSecond == 0.0 &&
                                     oneToTwoState.cells[1U].isostaticAdjustmentRateMetersPerSecond == 0.0));
    }
    // Hot zero-rigidity (T_e = 0 at 900 K) planetary-step continuity across g = 0, 1e-12, 1e-6 with gravity-scaled
    // slab pull: positive-gravity probes produce active trench loading, exact restoring-force balance, and analytical
    // gravity-scaled relaxation, while simultaneous F -> 0 and k -> 0 yields zero trench & surface relief at g = 0.
    const std::vector<secularThermal::SecularThermalCellState> hotZeroRigidityThermal(
        cellCount, {.mantlePotentialTemperatureKelvin = 1'640.0, .surfaceTemperatureKelvin = 900.0});
    const double hotSlabBuoyancy = computeSubductedSlabBuoyancyKilogramsPerSquareMeter(matureBasalt, 1'600.0, 900.0);
    bool hotZeroRigidityContinuous = true;
    for (const double probeGravity : {0.0, tinyGravity, aboveGravity}) {
        std::vector<tectonicPlates::TectonicPlateCellState> hotPlates;
        CrustPlanetState hotCrust{.cells = std::vector<CrustCellState>(cellCount, matureBasalt)};
        const double expectedHotForce = configureEquatorialSubductionArc(
            grid, computeSlabPullForcePerMeterNewtons(hotSlabBuoyancy, probeGravity), hotPlates, hotCrust);
        PlanetaryIsostasyPlanetState hotState = initializePlanetaryIsostasyState(grid);
        const bool succeeded = advancePlanetaryIsostasyPlanetState(grid, hotZeroRigidityThermal, hotPlates, hotCrust,
                                                                   1'600.0, probeGravity, true, true,
                                                                   isostaticRelaxationTimescaleSeconds, hotState);
        double deepestHotTrench = 0.0;
        double maximumAbsoluteSurface = 0.0;
        bool allZeroGravityTrenchExactZero = true;
        bool analyticalRelaxationMatched = succeeded;
        for (const auto& cell : hotState.cells) {
            deepestHotTrench = std::min(deepestHotTrench, cell.trenchFlexureMeters);
            maximumAbsoluteSurface = std::max(maximumAbsoluteSurface, std::abs(cell.surfaceElevationMeters));
            allZeroGravityTrenchExactZero &= cell.trenchFlexureMeters == 0.0;
            const double expectedSurface =
                -std::expm1(-probeGravity / standardGravity) * cell.equilibriumElevationMeters;
            analyticalRelaxationMatched &= isWithinTolerance(cell.surfaceElevationMeters, expectedSurface,
                                                             1.0e-12 * std::max(1.0e-15, std::abs(expectedSurface)));
        }
        const double integratedHotForce =
            integrateRestoringForceNewtons(grid, hotZeroRigidityThermal, hotCrust, hotState, probeGravity);
        const bool probeChecksPassed =
            probeGravity == 0.0
                ? (expectedHotForce == 0.0 && allZeroGravityTrenchExactZero && maximumAbsoluteSurface == 0.0)
                : (expectedHotForce < 0.0 && deepestHotTrench < -10.0 &&
                   isWithinTolerance(integratedHotForce, expectedHotForce, 1.0e-11 * std::abs(expectedHotForce)) &&
                   maximumAbsoluteSurface > 0.0 && maximumAbsoluteSurface < 1.0e-3);
        hotZeroRigidityContinuous &=
            analyticalRelaxationMatched && probeChecksPassed && std::abs(hotState.meanElevationMeters) < 1.0e-11;
    }
    requireSimulationCondition(
        failureCount,
        datumContinuityPassed && oneToTwoRateContinuous && hotZeroRigidityContinuous &&
            computeRelaxedIsostaticElevationMeters(2'000.0, 0.0, isostaticRelaxationTimescaleSeconds,
                                                   std::numeric_limits<double>::infinity()) == 2'000.0 &&
            isWithinTolerance(computeGravityScaledIsostaticRelaxationTimescaleSeconds(0.5 * standardGravity),
                              2.0 * isostaticRelaxationTimescaleSeconds, 1.0) &&
            std::isinf(computeGravityScaledIsostaticRelaxationTimescaleSeconds(0.0)),
        "Unified thin-shell zero-mean datum and continuous g=0 contract keep centered/uncentered surface, equilibrium, "
        "1:2-area dt=1e-12s rates, and hot Te=0 planetary steps continuous across g = 0 and g = 1e-6 m/s^2");
}

} // namespace derivean::simulation::test
