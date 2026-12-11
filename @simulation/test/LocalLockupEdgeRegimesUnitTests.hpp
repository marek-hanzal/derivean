// Cohesive local-lockup edge-regime test owner (315 lines): shares one L=3 SCVT fixture to verify bare-mantle
// lithosphere continuity across isothermal/inverted/mush regimes, cold-crust lids, melt-through fault erasure, and
// per-component rupture isolation.
#pragma once

#include "SimulationTestSupport.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/AssembleCandidateThermalCells.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/SelectCoherentPlateCores.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::simulation::test {

inline void verifyLocalLockupEdgeRegimeFixtures(int& failureCount) {
    using namespace secularThermal;
    using namespace tectonicPlates;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, 6'371'000.0);
    const std::size_t cellCount = grid->totalCellCount;

    // 1. Molten bare columns (g = 0, T_s >= T_m, NaN) yield 0 m solid lithosphere; near-isothermal solid mantle at
    //    g = 0 stays smoothly at 250 km across dT = 1 K -> 0.1 K -> 0 K; inverted T_s -> 2,080 K vanishes smoothly;
    //    cold 7 km solid crust over molten mantle (phi_m = 0.56) retains 7 km thickness and sustains an active plate.
    const double zeroGravityMoltenFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(2'500.0, 2'100.0, 1.0, 0.0);
    const double zeroGravityMoltenLithosphere =
        computeThermalLithosphereThicknessMeters(2'500.0, 2'100.0, zeroGravityMoltenFlux, 0.0);
    const double isothermalMoltenLithosphere = computeThermalLithosphereThicknessMeters(2'500.0, 2'500.0, 0.0, 0.0);
    const double solidOneKelvinFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'700.0, 1'699.0, 0.0, 0.0);
    const double solidTenthKelvinFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'700.0, 1'699.9, 0.0, 0.0);
    const double solidOneKelvinLithosphere =
        computeThermalLithosphereThicknessMeters(1'700.0, 1'699.0, solidOneKelvinFlux, 0.0);
    const double solidTenthKelvinLithosphere =
        computeThermalLithosphereThicknessMeters(1'700.0, 1'699.9, solidTenthKelvinFlux, 0.0);
    const double solidZeroKelvinLithosphere = computeThermalLithosphereThicknessMeters(1'700.0, 1'700.0, 0.0, 0.0);
    const double invertedNearLockupLithosphere = computeThermalLithosphereThicknessMeters(1'700.0, 2'079.0, 0.085);
    const double nonFiniteSurfaceLithosphere =
        computeThermalLithosphereThicknessMeters(1'700.0, std::numeric_limits<double>::quiet_NaN(), 0.085);
    // Partially molten mush (2,060 K, phi = 0.352, g = 9.81) must stay C^0 continuous across dT = +0.001 -> 0 ->
    // -0.001 K without jumping to 30 km, toggling plate ownership, or erasing fault damage on return.
    const double mushMeltFraction = computeMantleMeltFraction(2'060.0);
    const double mushPositiveFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(2'060.0, 2'059.999, mushMeltFraction, 9.80665);
    const double mushNegativeFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(2'060.0, 2'060.001, mushMeltFraction, 9.80665);
    const double mushPositiveLithosphere =
        computeThermalLithosphereThicknessMeters(2'060.0, 2'059.999, mushPositiveFlux, 9.80665);
    const double mushIsothermalLithosphere = computeThermalLithosphereThicknessMeters(2'060.0, 2'060.0, 0.0, 9.80665);
    const double mushNegativeLithosphere =
        computeThermalLithosphereThicknessMeters(2'060.0, 2'060.001, mushNegativeFlux, 9.80665);
    const double mushZeroGravityPositiveFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(2'060.0, 2'059.999, mushMeltFraction, 0.0);
    const double mushZeroGravityPositiveLithosphere =
        computeThermalLithosphereThicknessMeters(2'060.0, 2'059.999, mushZeroGravityPositiveFlux, 0.0);
    const double mushZeroGravityIsothermalLithosphere =
        computeThermalLithosphereThicknessMeters(2'060.0, 2'060.0, 0.0, 0.0);
    const bool mushIsothermalContinuous =
        mushPositiveLithosphere > 0.1 && mushPositiveLithosphere < 10.0 &&
        std::abs(mushIsothermalLithosphere - mushPositiveLithosphere) < 1.0e-3 &&
        std::abs(mushNegativeLithosphere - mushIsothermalLithosphere) < 1.0e-3 &&
        std::abs(mushZeroGravityIsothermalLithosphere - mushZeroGravityPositiveLithosphere) < 1.0e-3;
    auto isothermalDamagePlates = initializeTectonicPlatePlanetState(*grid);
    for (auto& edgeState : isothermalDamagePlates.edges) {
        edgeState.damage = 0.70;
    }
    const auto buildMushIsothermalCells = [&](double surfaceTemperatureKelvin, double flux) {
        const double lithosphere =
            computeThermalLithosphereThicknessMeters(2'060.0, surfaceTemperatureKelvin, flux, 9.80665);
        return std::vector<SecularThermalCellState>(
            cellCount, SecularThermalCellState{.mantlePotentialTemperatureKelvin = 2'060.0,
                                               .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
                                               .mantleMeltFraction = mushMeltFraction,
                                               .thermalLithosphereThicknessMeters = lithosphere,
                                               .mantleDynamicViscosityPascalSeconds = 1.0e21});
    };
    const auto mushPlusCells = buildMushIsothermalCells(2'059.999, mushPositiveFlux);
    const auto mushZeroCells = buildMushIsothermalCells(2'060.0, 0.0);
    const auto mushMinusCells = buildMushIsothermalCells(2'060.001, mushNegativeFlux);
    auto mushCrossingPlates = initializeTectonicPlatePlanetState(*grid);
    const bool mushNeverSpuriousPlate =
        advanceTectonicPlatePlanetState(*grid, mushPlusCells, 2'060.0, 9.80665, true, 0.0, 2.0e6, mushCrossingPlates) &&
        mushCrossingPlates.activePlateCount == 0U &&
        advanceTectonicPlatePlanetState(*grid, mushZeroCells, 2'060.0, 9.80665, true, 0.0, 2.0e6, mushCrossingPlates) &&
        mushCrossingPlates.activePlateCount == 0U &&
        advanceTectonicPlatePlanetState(*grid, mushMinusCells, 2'060.0, 9.80665, true, 0.0, 2.0e6,
                                        mushCrossingPlates) &&
        mushCrossingPlates.activePlateCount == 0U;
    // Solid 1,700 K column crossing +0.001 -> 0 -> -0.001 -> +0.001 K retains stored fault damage without wiping.
    const auto buildSolidIsothermalCells = [&](double surfaceTemperatureKelvin) {
        const double flux =
            computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'700.0, surfaceTemperatureKelvin, 0.0, 9.80665);
        const double lithosphere =
            computeThermalLithosphereThicknessMeters(1'700.0, surfaceTemperatureKelvin, flux, 9.80665);
        return std::vector<SecularThermalCellState>(
            cellCount, SecularThermalCellState{.mantlePotentialTemperatureKelvin = 1'700.0,
                                               .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
                                               .mantleMeltFraction = 0.0,
                                               .thermalLithosphereThicknessMeters = lithosphere,
                                               .mantleDynamicViscosityPascalSeconds = 1.0e22});
    };
    const bool solidIsothermalRetainsDamage =
        advanceTectonicPlatePlanetState(*grid, buildSolidIsothermalCells(1'699.999), 1'700.0, 9.80665, true, 0.0, 2.0e6,
                                        isothermalDamagePlates) &&
        advanceTectonicPlatePlanetState(*grid, buildSolidIsothermalCells(1'700.0), 1'700.0, 9.80665, true, 0.0, 2.0e6,
                                        isothermalDamagePlates) &&
        advanceTectonicPlatePlanetState(*grid, buildSolidIsothermalCells(1'700.001), 1'700.0, 9.80665, true, 0.0, 2.0e6,
                                        isothermalDamagePlates) &&
        advanceTectonicPlatePlanetState(*grid, buildSolidIsothermalCells(1'699.999), 1'700.0, 9.80665, true, 0.0, 2.0e6,
                                        isothermalDamagePlates) &&
        isothermalDamagePlates.activePlateCount >= 1U && isothermalDamagePlates.meanLithosphereDamage > 0.69;

    crustEvolution::CrustCellState coldSevenKilometerCrust{};
    coldSevenKilometerCrust.crustThicknessMeters = 7'000.0;
    coldSevenKilometerCrust.crustMeanTemperatureKelvin = 1'000.0;
    const double coldCrustOverMoltenThickness = computeSolidCrustThicknessMeters(coldSevenKilometerCrust);

    std::vector<SecularThermalCellState> lidOverMoltenCells(cellCount);
    const double moltenMantleMeltFraction = computeMantleMeltFraction(2'150.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto velocity = math::scaleVector(
            math::projectOntoTangentPlane(math::Vector3Double{0.0, 1.0, 0.0}, grid->cellDirections[cellIndex]), 5.0e-9);
        const bool northSolidLid = grid->cellDirections[cellIndex].coordinateY >= 0.0;
        lidOverMoltenCells[cellIndex] = SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = 2'150.0,
            .surfaceTemperatureKelvin = northSolidLid ? 300.0 : 2'100.0,
            .mantleMeltFraction = moltenMantleMeltFraction,
            .thermalLithosphereThicknessMeters = northSolidLid ? coldCrustOverMoltenThickness : 0.0,
            .mantleDynamicViscosityPascalSeconds = 1.0e21,
            .mantleHorizontalVelocityMetersPerSecond = velocity,
            .mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity),
        };
    }
    auto lidOverMoltenPlates = initializeTectonicPlatePlanetState(*grid);
    const bool lidOverMoltenSucceeded = advanceTectonicPlatePlanetState(
        *grid, lidOverMoltenCells, 2'150.0, 9.80665, true, 1.0e6 * secondsPerYear, 2.0e6, lidOverMoltenPlates);
    bool lidOverMoltenPartitionValid = lidOverMoltenPlates.activePlateCount >= 1U;
    double northLidMaximumStress = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool northSolidLid = grid->cellDirections[cellIndex].coordinateY >= 0.0;
        const auto& cellPlate = lidOverMoltenPlates.cells[cellIndex];
        if (northSolidLid) {
            lidOverMoltenPartitionValid = lidOverMoltenPartitionValid && cellPlate.plateIdentifier != 0U;
            northLidMaximumStress = std::max(northLidMaximumStress, cellPlate.lithosphereStressPascals);
        } else {
            lidOverMoltenPartitionValid = lidOverMoltenPartitionValid && cellPlate.plateIdentifier == 0U &&
                                          cellPlate.lithosphereStressPascals == 0.0;
        }
    }
    requireSimulationCondition(
        failureCount,
        zeroGravityMoltenLithosphere == 0.0 && isothermalMoltenLithosphere == 0.0 &&
            std::abs(solidOneKelvinLithosphere - maximumThermalLithosphereThicknessMeters) < 1.0e-6 &&
            std::abs(solidTenthKelvinLithosphere - maximumThermalLithosphereThicknessMeters) < 1.0e-6 &&
            std::abs(solidZeroKelvinLithosphere - maximumThermalLithosphereThicknessMeters) < 1.0e-6 &&
            invertedNearLockupLithosphere > 0.0 && invertedNearLockupLithosphere < 2'000.0 &&
            nonFiniteSurfaceLithosphere == 0.0 && mushIsothermalContinuous && mushNeverSpuriousPlate &&
            solidIsothermalRetainsDamage && std::abs(coldCrustOverMoltenThickness - 7'000.0) < 1.0e-9 &&
            lidOverMoltenSucceeded && lidOverMoltenPartitionValid && northLidMaximumStress > 1.0e5,
        "Molten/NaN bare columns have 0 m solid lithosphere, near-isothermal solid mantle stays 250 km smoothly, "
        "inverted hot surfaces vanish continuously, and cold 7 km crust over molten mantle sustains an active lid");

    // 2. Sub-5 km melt-through consistency AND forward/reverse melting hysteresis (liquefaction erases fault memory).
    std::vector<SecularThermalCellState> meltThroughCells(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        meltThroughCells[cellIndex] = SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = 1'650.0,
            .surfaceTemperatureKelvin = 300.0,
            .mantleMeltFraction = 0.0,
            .thermalLithosphereThicknessMeters = cellIndex == 0U ? 2'000.0 : 35'000.0,
            .mantleDynamicViscosityPascalSeconds = 1.0e22,
        };
    }
    auto meltThroughPlates = initializeTectonicPlatePlanetState(*grid);
    const bool meltThroughStepSucceeded = advanceTectonicPlatePlanetState(
        *grid, meltThroughCells, 1'650.0, 9.80665, true, 1.0e6 * secondsPerYear, 5.0e6, meltThroughPlates);
    const bool meltThroughConsistent = meltThroughStepSucceeded && meltThroughPlates.cells[0U].plateIdentifier == 0U &&
                                       meltThroughPlates.cells[0U].lithosphereStressPascals == 0.0 &&
                                       meltThroughPlates.cells[0U].lithosphereDamage == 0.0 &&
                                       meltThroughPlates.cells[1U].plateIdentifier != 0U;

    auto hysteresisPlates = lidOverMoltenPlates;
    for (auto& edgeState : hysteresisPlates.edges) {
        edgeState.damage = 0.65;
    }
    std::vector<SecularThermalCellState> liquefiedCells(
        cellCount, SecularThermalCellState{.mantlePotentialTemperatureKelvin = 2'500.0,
                                           .surfaceTemperatureKelvin = 2'100.0,
                                           .mantleMeltFraction = 1.0,
                                           .thermalLithosphereThicknessMeters = 0.0,
                                           .mantleDynamicViscosityPascalSeconds = 100.0});
    const bool liquefiedWipedFaults =
        advanceTectonicPlatePlanetState(*grid, liquefiedCells, 2'500.0, 9.80665, true, 1.0e6 * secondsPerYear, 3.0e6,
                                        hysteresisPlates) &&
        hysteresisPlates.activePlateCount == 0U && hysteresisPlates.meanLithosphereDamage == 0.0;
    std::vector<SecularThermalCellState> resolidifiedCells(
        cellCount, SecularThermalCellState{.mantlePotentialTemperatureKelvin = 1'700.0,
                                           .surfaceTemperatureKelvin = 300.0,
                                           .mantleMeltFraction = 0.0,
                                           .thermalLithosphereThicknessMeters = 10'000.0,
                                           .mantleDynamicViscosityPascalSeconds = 1.0e22});
    const bool resolidifiedIntact = advanceTectonicPlatePlanetState(*grid, resolidifiedCells, 1'700.0, 9.80665, true,
                                                                    1.0e6 * secondsPerYear, 4.0e6, hysteresisPlates) &&
                                    hysteresisPlates.activePlateCount == 1U &&
                                    hysteresisPlates.meanLithosphereDamage == 0.0;
    requireSimulationCondition(
        failureCount, meltThroughConsistent && liquefiedWipedFaults && resolidifiedIntact,
        "Sub-5 km melt-through cells lose strength and plate ownership consistently across stress/segmentation, and "
        "liquefaction irreversibly erases brittle fault memory so re-solidification starts intact");

    // 3. Per-component rupture threshold & core isolation: adding a remote intact South island across a molten equator
    //    never collapses a ruptured North island (4.5% local rupture -> >= 2 plates) into 1 plate; isolated frost dots
    //    drop cleanly and single-cell floating plates stay SPD.
    std::vector<SecularThermalCellState> northOnlyCells(cellCount, liquefiedCells[0U]);
    std::vector<SecularThermalCellState> northAndIntactSouthCells(cellCount, liquefiedCells[0U]);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& direction = grid->cellDirections[cellIndex];
        if (direction.coordinateY > 0.35) {
            const math::Vector3Double driveAxis =
                direction.coordinateX >= 0.0 ? math::Vector3Double{0.0, 0.0, 1.0} : math::Vector3Double{0.0, 0.0, -1.0};
            const auto velocity = math::scaleVector(math::projectOntoTangentPlane(driveAxis, direction), 2.0e-9);
            const SecularThermalCellState northCell{
                .mantlePotentialTemperatureKelvin = 1'700.0,
                .surfaceTemperatureKelvin = 300.0,
                .mantleMeltFraction = 0.0,
                .thermalLithosphereThicknessMeters = 35'000.0,
                .mantleDynamicViscosityPascalSeconds = 1.0e22,
                .mantleHorizontalVelocityMetersPerSecond = velocity,
                .mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity),
            };
            northOnlyCells[cellIndex] = northCell;
            northAndIntactSouthCells[cellIndex] = northCell;
        } else if (direction.coordinateY < -0.35) {
            const auto velocity =
                math::scaleVector(math::projectOntoTangentPlane(math::Vector3Double{1.0, 0.0, 0.0}, direction), 5.0e-8);
            northAndIntactSouthCells[cellIndex] = {
                .mantlePotentialTemperatureKelvin = 1'700.0,
                .surfaceTemperatureKelvin = 300.0,
                .mantleMeltFraction = 0.0,
                .thermalLithosphereThicknessMeters = 35'000.0,
                .mantleDynamicViscosityPascalSeconds = 1.0e22,
                .mantleHorizontalVelocityMetersPerSecond = velocity,
                .mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity),
            };
        }
    }
    auto northOnlyPlates = initializeTectonicPlatePlanetState(*grid);
    auto northAndSouthPlates = initializeTectonicPlatePlanetState(*grid);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid->edges.size(); ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        const auto& firstDirection = grid->cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid->cellDirections[edge.secondCellIndex];
        if (firstDirection.coordinateY > 0.35 && secondDirection.coordinateY > 0.35 &&
            (firstDirection.coordinateX >= 0.0) != (secondDirection.coordinateX >= 0.0)) {
            northOnlyPlates.edges[edgeIndex].damage = 0.85;
            northAndSouthPlates.edges[edgeIndex].damage = 0.85;
        }
    }
    const bool northOnlySucceeded =
        advanceTectonicPlatePlanetState(*grid, northOnlyCells, 2'100.0, 9.80665, true, 0.0, 5.0e6, northOnlyPlates);
    const bool northAndSouthSucceeded = advanceTectonicPlatePlanetState(*grid, northAndIntactSouthCells, 2'100.0,
                                                                        9.80665, true, 0.0, 5.0e6, northAndSouthPlates);
    std::vector<std::uint32_t> northPlatesAlone;
    std::vector<std::uint32_t> northPlatesWithSouth;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid->cellDirections[cellIndex].coordinateY > 0.35) {
            const std::uint32_t aloneIdentifier = northOnlyPlates.cells[cellIndex].plateIdentifier;
            const std::uint32_t pairedIdentifier = northAndSouthPlates.cells[cellIndex].plateIdentifier;
            if (aloneIdentifier != 0U &&
                std::ranges::find(northPlatesAlone, aloneIdentifier) == northPlatesAlone.end()) {
                northPlatesAlone.push_back(aloneIdentifier);
            }
            if (pairedIdentifier != 0U &&
                std::ranges::find(northPlatesWithSouth, pairedIdentifier) == northPlatesWithSouth.end()) {
                northPlatesWithSouth.push_back(pairedIdentifier);
            }
        }
    }
    auto singleFrostCells = liquefiedCells;
    singleFrostCells[0U] = resolidifiedCells[0U];
    auto singleFrostPlates = initializeTectonicPlatePlanetState(*grid);
    const bool singleFrostDropped = advanceTectonicPlatePlanetState(*grid, singleFrostCells, 2'500.0, 9.80665, true,
                                                                    1.0e6 * secondsPerYear, 5.0e6, singleFrostPlates) &&
                                    singleFrostPlates.activePlateCount == 0U;
    singleFrostCells[10U] = resolidifiedCells[10U];
    auto twoFloatingPlates = initializeTectonicPlatePlanetState(*grid);
    twoFloatingPlates.cells[0U].plateIdentifier = 1U;
    twoFloatingPlates.cells[10U].plateIdentifier = 2U;
    const bool twoFloatingValid =
        solvePlateEulerMotionAndBoundaries(*grid, singleFrostCells, 9.80665, twoFloatingPlates) &&
        twoFloatingPlates.activePlateCount == 2U &&
        std::isfinite(twoFloatingPlates.rootMeanSquarePlateSpeedMetersPerSecond);

    requireSimulationCondition(
        failureCount,
        northOnlySucceeded && northAndSouthSucceeded && northPlatesAlone.size() >= 2U &&
            northPlatesWithSouth.size() == northPlatesAlone.size() &&
            northAndSouthPlates.activePlateCount == northPlatesWithSouth.size() + 1U && singleFrostDropped &&
            twoFloatingValid,
        "Per-component rupture threshold and core selection keep a ruptured North island multi-plate regardless of a "
        "remote intact fast South island, isolated frost dots drop cleanly, and 1-cell floating plates stay SPD");
}

} // namespace derivean::simulation::test
