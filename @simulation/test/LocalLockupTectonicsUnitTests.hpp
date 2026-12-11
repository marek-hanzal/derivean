// Cohesive local-lockup tectonic asymmetry & finite-disk drag unit tests (256 lines): validates 50/50 asymmetric
// hemispheres, remote-heating non-wiping, 70/30 molten caps, disconnected polar caps, and analytic disk spin drag.
#pragma once

#include "SimulationTestSupport.hpp"
#include "crust-evolution/fn/AdvanceCrustEvolution.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "tectonic-plates/fn/AdvanceTectonicPlates.hpp"
#include "tectonic-plates/fn/SolvePlateEulerMotion.hpp"
#include "tectonic-plates/fn/SymmetricTensor3x3Operations.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <vector>

namespace derivean::simulation::test {

inline void verifyLocalLockupTectonicFixtures(int& failureCount) {
    using namespace secularThermal;
    using namespace tectonicPlates;

    constexpr double secondsPerYear = chronology::secondsPerJulianYear;
    const auto grid = sphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(3U, 6'371'000.0);
    const std::size_t cellCount = grid->totalCellCount;
    const double solidCoolingFlux = computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'700.0, 300.0, 0.0, 9.80665);

    const auto makeSolidCell = [&](std::size_t cellIndex, double meridionalSpeedMetersPerSecond) {
        const auto& direction = grid->cellDirections[cellIndex];
        const auto velocity =
            math::scaleVector(math::projectOntoTangentPlane(math::Vector3Double{0.0, 1.0, 0.0}, direction),
                              meridionalSpeedMetersPerSecond);
        return SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = 1'700.0,
            .surfaceTemperatureKelvin = 300.0,
            .mantleMeltFraction = 0.0,
            .geothermalHeatFluxWattsPerSquareMeter = solidCoolingFlux,
            .thermalLithosphereThicknessMeters = 35'000.0,
            .mantleDynamicViscosityPascalSeconds = 1.0e22,
            .mantleHorizontalVelocityMetersPerSecond = velocity,
            .mantleHorizontalSpeedMetersPerSecond = math::computeVectorLength(velocity),
        };
    };
    const auto makeMoltenCell = [&]() {
        return SecularThermalCellState{
            .mantlePotentialTemperatureKelvin = 2'500.0,
            .surfaceTemperatureKelvin = 2'100.0,
            .mantleMeltFraction = 1.0,
            .geothermalHeatFluxWattsPerSquareMeter = 1'500.0,
            .thermalLithosphereThicknessMeters = 0.0,
            .mantleDynamicViscosityPascalSeconds = 100.0,
        };
    };

    // 1. Asymmetric 50/50 planet (solid North, molten South -> global meanPhi ~ 0.50 > 0.40):
    //    North retains mechanical stress, pre-existing damage history, and coherent plate(s), while South stays liquid.
    std::vector<SecularThermalCellState> hemisphereCells(cellCount);
    double hemisphereMeanTemperature = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        hemisphereCells[cellIndex] =
            grid->cellDirections[cellIndex].coordinateY >= 0.0 ? makeSolidCell(cellIndex, 5.0e-9) : makeMoltenCell();
        hemisphereMeanTemperature +=
            hemisphereCells[cellIndex].mantlePotentialTemperatureKelvin * grid->cellAreasSquareMeters[cellIndex];
    }
    hemisphereMeanTemperature /= grid->totalSurfaceAreaSquareMeters;

    auto hemispherePlates = initializeTectonicPlatePlanetState(*grid);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid->edges.size(); ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        if (grid->cellDirections[edge.firstCellIndex].coordinateY >= 0.0 &&
            grid->cellDirections[edge.secondCellIndex].coordinateY >= 0.0) {
            hemispherePlates.edges[edgeIndex].damage = 0.60;
        }
    }
    const bool hemisphereStepSucceeded =
        advanceTectonicPlatePlanetState(*grid, hemisphereCells, hemisphereMeanTemperature, 9.80665, true,
                                        1.0e6 * secondsPerYear, 5.0e6, hemispherePlates);
    std::size_t northCount = 0U;
    std::size_t northPlatedCount = 0U;
    std::size_t southPlatedCount = 0U;
    double northMaximumStress = 0.0;
    double northMaximumDamage = 0.0;
    double southMaximumStress = 0.0;
    double southMaximumDamage = 0.0;
    double southMaximumSpeed = 0.0;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellPlate = hemispherePlates.cells[cellIndex];
        if (grid->cellDirections[cellIndex].coordinateY >= 0.0) {
            ++northCount;
            if (cellPlate.plateIdentifier != 0U) {
                ++northPlatedCount;
            }
            northMaximumStress = std::max(northMaximumStress, cellPlate.lithosphereStressPascals);
            northMaximumDamage = std::max(northMaximumDamage, cellPlate.lithosphereDamage);
        } else {
            if (cellPlate.plateIdentifier != 0U) {
                ++southPlatedCount;
            }
            southMaximumStress = std::max(southMaximumStress, cellPlate.lithosphereStressPascals);
            southMaximumDamage = std::max(southMaximumDamage, cellPlate.lithosphereDamage);
            southMaximumSpeed = std::max(southMaximumSpeed, cellPlate.plateSpeedMetersPerSecond);
        }
    }
    requireSimulationCondition(
        failureCount,
        hemisphereStepSucceeded && hemispherePlates.activePlateCount >= 1U && northPlatedCount == northCount &&
            northMaximumStress > 1.0e6 && northMaximumDamage > 0.40 && southPlatedCount == 0U &&
            southMaximumStress == 0.0 && southMaximumDamage == 0.0 && southMaximumSpeed == 0.0,
        "Asymmetric 50/50 planet keeps solid hemisphere mechanically active with intact damage while molten "
        "hemisphere has zero plates, stress, and damage");

    // 2. Remote heating invariance: heating South from solid to 2,500 K magma ocean never wipes North's fault damage
    //    or disables solid plate assignment on North.
    std::vector<SecularThermalCellState> allSolidCells(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        allSolidCells[cellIndex] = makeSolidCell(cellIndex, 5.0e-9);
    }
    auto baselinePlates = initializeTectonicPlatePlanetState(*grid);
    for (std::size_t edgeIndex = 0U; edgeIndex < grid->edges.size(); ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        if (grid->cellDirections[edge.firstCellIndex].coordinateY >= 0.0 &&
            grid->cellDirections[edge.secondCellIndex].coordinateY >= 0.0) {
            baselinePlates.edges[edgeIndex].damage = 0.60;
        }
    }
    const bool baselineStepSucceeded = advanceTectonicPlatePlanetState(*grid, allSolidCells, 1'700.0, 9.80665, true,
                                                                       1.0e6 * secondsPerYear, 5.0e6, baselinePlates);
    double northInteriorDamageHeated = 0.0;
    double northInteriorDamageBaseline = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < grid->edges.size(); ++edgeIndex) {
        const auto& edge = grid->edges[edgeIndex];
        if (grid->cellDirections[edge.firstCellIndex].coordinateY >= 0.35 &&
            grid->cellDirections[edge.secondCellIndex].coordinateY >= 0.35) {
            northInteriorDamageHeated = std::max(northInteriorDamageHeated, hemispherePlates.edges[edgeIndex].damage);
            northInteriorDamageBaseline = std::max(northInteriorDamageBaseline, baselinePlates.edges[edgeIndex].damage);
        }
    }
    requireSimulationCondition(
        failureCount,
        baselineStepSucceeded && northInteriorDamageBaseline > 0.40 && northInteriorDamageHeated > 0.40 &&
            northPlatedCount == northCount,
        "Remote magma-ocean heating on opposite hemisphere never wipes solid hemisphere damage history or plates");

    // 3. Opposite asymmetry (70% solid + 30% molten cap -> global meanPhi ~ 0.30 <= 0.40):
    //    molten cap cells stay plateIdentifier == 0, zero stress/damage, and zero quench crust.
    const double cooledMeltFlux =
        computeMantleGeothermalHeatFluxWattsPerSquareMeter(1'950.0, 300.0, computeMantleMeltFraction(1'950.0), 9.80665);
    std::vector<SecularThermalCellState> moltenCapCells(cellCount);
    double moltenCapMeanTemperature = 0.0;
    std::size_t moltenCapCellCount = 0U;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const bool inMoltenCap = grid->cellDirections[cellIndex].coordinateY < -0.40;
        if (inMoltenCap) {
            moltenCapCells[cellIndex] = makeMoltenCell();
            ++moltenCapCellCount;
        } else {
            moltenCapCells[cellIndex] = makeSolidCell(cellIndex, 5.0e-9);
            moltenCapCells[cellIndex].mantlePotentialTemperatureKelvin = 1'950.0;
            moltenCapCells[cellIndex].mantleMeltFraction = computeMantleMeltFraction(1'950.0);
            moltenCapCells[cellIndex].geothermalHeatFluxWattsPerSquareMeter = cooledMeltFlux;
            moltenCapCells[cellIndex].mantleToCrustHeatFluxWattsPerSquareMeter = cooledMeltFlux;
        }
        moltenCapMeanTemperature +=
            moltenCapCells[cellIndex].mantlePotentialTemperatureKelvin * grid->cellAreasSquareMeters[cellIndex];
    }
    moltenCapMeanTemperature /= grid->totalSurfaceAreaSquareMeters;

    auto moltenCapPlates = initializeTectonicPlatePlanetState(*grid);
    const bool moltenCapPlatesSucceeded = advanceTectonicPlatePlanetState(
        *grid, moltenCapCells, moltenCapMeanTemperature, 9.80665, true, 1.0e6 * secondsPerYear, 5.0e6, moltenCapPlates);
    auto moltenCapCrust = crustEvolution::initializeCrustPlanetState(*grid, mantleTotalMassKilograms);
    const bool moltenCapCrustSucceeded = crustEvolution::advanceCrustEvolutionPlanetState(
        *grid, moltenCapCells, moltenCapPlates, moltenCapMeanTemperature, 9.80665, true, 1.0e6 * secondsPerYear,
        5.0e6 * secondsPerYear, moltenCapCrust);
    bool moltenCapClean = moltenCapCellCount > 0U;
    double minimumSolidCrustMeters = 1.0e9;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (grid->cellDirections[cellIndex].coordinateY < -0.40) {
            const auto& cellPlate = moltenCapPlates.cells[cellIndex];
            if (cellPlate.plateIdentifier != 0U || cellPlate.lithosphereStressPascals != 0.0 ||
                cellPlate.lithosphereDamage != 0.0 || cellPlate.plateSpeedMetersPerSecond != 0.0 ||
                moltenCapCrust.cells[cellIndex].crustThicknessMeters != 0.0) {
                moltenCapClean = false;
            }
        } else {
            minimumSolidCrustMeters =
                std::min(minimumSolidCrustMeters, moltenCapCrust.cells[cellIndex].crustThicknessMeters);
        }
    }
    requireSimulationCondition(
        failureCount,
        moltenCapPlatesSucceeded && moltenCapCrustSucceeded && moltenCapClean && minimumSolidCrustMeters > 1'000.0,
        "Molten cap inside globally locked-up planet stays unplated with zero stress, zero damage, and zero quench "
        "crust while solid exterior quenches basalt");

    // 4. Disconnected polar caps across molten equator + exact analytic finite-disk normal-axis drag check.
    std::vector<SecularThermalCellState> twoCapsCells(cellCount);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        twoCapsCells[cellIndex] = std::abs(grid->cellDirections[cellIndex].coordinateY) > 0.50
                                      ? makeSolidCell(cellIndex, 0.0)
                                      : makeMoltenCell();
    }
    auto twoCapsPlates = initializeTectonicPlatePlanetState(*grid);
    const bool twoCapsSucceeded = advanceTectonicPlatePlanetState(*grid, twoCapsCells, 2'100.0, 9.80665, true,
                                                                  1.0e6 * secondsPerYear, 5.0e6, twoCapsPlates);
    std::uint32_t northCapIdentifier = 0U;
    std::uint32_t southCapIdentifier = 0U;
    bool capsPartitionExact =
        twoCapsPlates.activePlateCount == 2U && !twoCapsPlates.plateTectonicsOnsetAgeYears.has_value();
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateY = grid->cellDirections[cellIndex].coordinateY;
        const std::uint32_t identifier = twoCapsPlates.cells[cellIndex].plateIdentifier;
        if (coordinateY > 0.50) {
            northCapIdentifier = northCapIdentifier == 0U ? identifier : northCapIdentifier;
            capsPartitionExact = capsPartitionExact && identifier != 0U && identifier == northCapIdentifier;
        } else if (coordinateY < -0.50) {
            southCapIdentifier = southCapIdentifier == 0U ? identifier : southCapIdentifier;
            capsPartitionExact = capsPartitionExact && identifier != 0U && identifier == southCapIdentifier;
        } else {
            capsPartitionExact = capsPartitionExact && identifier == 0U;
        }
    }
    capsPartitionExact = capsPartitionExact && northCapIdentifier != southCapIdentifier;

    // Analytic finite-disk spin tensor M = c * A * (|r|^2 I - r r^T) + c * (A^2 / (2*pi)) * n n^T:
    // pure normal torque T = T_n * n must invert to exact omega = (T_n / (c * A^2 / (2*pi))) * n.
    const double diskArea = 2.0e11;
    const double basalDragCoefficient = 1.25e16;
    const math::Vector3Double diskNormal = math::normalizeVector(math::Vector3Double{0.3, -0.6, 0.7});
    const math::Vector3Double diskPosition = math::scaleVector(diskNormal, 6'371'000.0);
    const double normalSpinDrag = basalDragCoefficient * ((diskArea * diskArea) / (2.0 * std::numbers::pi));
    SymmetricTensor3x3 singleDiskTensor{};
    accumulateRotationResistanceTensor(singleDiskTensor, diskPosition, basalDragCoefficient * diskArea);
    accumulateFiniteCellNormalResistanceTensor(singleDiskTensor, diskNormal, normalSpinDrag);
    const double appliedNormalTorque = 1.0e24;
    const math::Vector3Double solvedDiskOmega =
        solveSymmetricPositiveDefinite3x3(singleDiskTensor, math::scaleVector(diskNormal, appliedNormalTorque));
    const math::Vector3Double expectedDiskOmega = math::scaleVector(diskNormal, appliedNormalTorque / normalSpinDrag);
    const double normalSpinRelativeError =
        math::computeVectorLength(math::subtractVectors(solvedDiskOmega, expectedDiskOmega)) /
        math::computeVectorLength(expectedDiskOmega);

    requireSimulationCondition(
        failureCount, twoCapsSucceeded && capsPartitionExact && normalSpinRelativeError < 1.0e-11,
        "Disconnected solid polar caps form 2 independent plates across a molten equator and finite-disk normal-axis "
        "drag matches exact continuum spin inertia c * A^2 / (2*pi) to <1e-11");
}

} // namespace derivean::simulation::test
