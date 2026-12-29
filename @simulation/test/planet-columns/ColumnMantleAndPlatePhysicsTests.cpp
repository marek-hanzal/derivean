// Focused verification suite for P0 plume basal-slope force (Pascal's law), SIM-PHYS-01 mantle convection
// (locally conservative overturning without antipodal teleportation, unchoked open-ocean plumes, medium-scale
// spectrum), and P1 plate velocity solver accuracy & localization (exact 0.5x symmetric transform shear, smooth
// subduction polarity & intra-oceanic suction, sharp plate boundaries at 6-10 cm/yr, Archean shear-zone memory,
// and dt <= 10 yr yield continuity).
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/constant/ColumnMantleConstants.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-mantle/fn/MantleEnergyTransportSteps.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/EvaluateSecularPlateKinematics.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/fn/PlateVelocitySolverStages.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::simulation::test {
namespace {

void configureUniformTestColumn(planetColumns::PlanetColumns& columns, std::uint32_t cellIndex,
                                double surfaceTemperatureKelvin, double mantleTemperatureKelvin,
                                double lithosphereThicknessMeters, double basaltThicknessMeters,
                                double felsicThicknessMeters, double cratonicKeelThicknessMeters) {
    const double cellArea = columns.grid->cellAreasSquareMeters[cellIndex];
    const double basaltMass =
        basaltThicknessMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * cellArea;
    const double felsicMass =
        felsicThicknessMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea;
    columns.surfaceTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.crustTemperatureKelvin[cellIndex] = surfaceTemperatureKelvin;
    columns.mantleTemperatureKelvin[cellIndex] = mantleTemperatureKelvin;
    columns.surfaceLiquidFraction[cellIndex] = 0.0;
    columns.lithosphereThicknessMeters[cellIndex] = lithosphereThicknessMeters;
    columns.basaltThicknessMeters[cellIndex] = basaltThicknessMeters;
    columns.felsicThicknessMeters[cellIndex] = felsicThicknessMeters;
    columns.cratonicKeelThicknessMeters[cellIndex] = cratonicKeelThicknessMeters;
    columns.basaltMassKilograms[cellIndex] = basaltMass;
    columns.felsicMassKilograms[cellIndex] = felsicMass;
    columns.surfaceIronMassKilograms[cellIndex] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(columns, cellIndex);
    const double crustMass = basaltMass + felsicMass;
    const double felsicFraction = crustMass > 0.0 ? (felsicMass / crustMass) : 0.0;
    columns.crustInternalEnergyJoules[cellIndex] =
        crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(surfaceTemperatureKelvin, felsicFraction);
    columns.mantleInternalEnergyJoules[cellIndex] =
        columns.mantleMassKilograms[cellIndex] *
        planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(mantleTemperatureKelvin);
}

[[nodiscard]] double evaluateLegendrePolynomial(std::uint32_t degree, double cosineTheta) noexcept {
    if (degree == 0U) {
        return 1.0;
    }
    double previous = 1.0;
    double current = cosineTheta;
    for (std::uint32_t order = 2U; order <= degree; ++order) {
        const double next = ((2.0 * static_cast<double>(order) - 1.0) * cosineTheta * current -
                             (static_cast<double>(order) - 1.0) * previous) /
                            static_cast<double>(order);
        previous = current;
        current = next;
    }
    return current;
}

void checkPlumePascalsLawAndOutwardPush(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Plume Pascal's law L4 fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);

    // 1. Exact Pascal's law: uniform +100 K mantle (T_m = 1750 K everywhere, T_s = T_m and zero crust so crustAndLid
    //    GPE == 0 identically) with steep lithosphere thickness gradient H_L in [10 km, 150 km] must yield exact 0.0 N
    //    horizontal plume driving force everywhere (zero phantom basal-slope compression into thin ridges).
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateX = grid.cellDirections[cellIndex].coordinateX;
        const double lithosphereThicknessMeters = 10'000.0 + 70'000.0 * (1.0 - coordinateX); // 10 km at +X .. 150 km -X
        configureUniformTestColumn(*columns, cellIndex, 1750.0, 1750.0, lithosphereThicknessMeters, 0.0, 0.0, 0.0);
        columns->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
        columns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
    }
    columnTectonics::PlateVelocityWorkspace workspace{};
    static_cast<void>(columnTectonics::detail::preparePlateDrivingForcesAndWarmStart(
        *columns, cellChunkSize, cellChunkCount, workspace, &workQueue));

    double maximumUniformTemperatureForceNewtons = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        maximumUniformTemperatureForceNewtons =
            std::max(maximumUniformTemperatureForceNewtons,
                     core::computeVectorLength(workspace.baseRightHandSideNoSlab[cellIndex]));
    }
    requireSimulationCondition(failures, maximumUniformTemperatureForceNewtons == 0.0,
                               "Pascal's law: uniform +100 K mantle over 10-150 km H_L gives exact 0.0 N plume force");

    // 2. Localized hot plume peak at +X with thinned plume-head lithosphere (15 km at +X, 120 km at flanks): force on
    //    every flank cell must push strictly OUTWARD away from the hot plume peak (+X -> -X), never backward into it.
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double coordinateX = grid.cellDirections[cellIndex].coordinateX;
        const double plumeExcessKelvin = 150.0 * std::max(0.0, coordinateX);
        const double mantleTemperatureKelvin = 1650.0 + plumeExcessKelvin;
        const double lithosphereThicknessMeters = 120'000.0 - 105'000.0 * std::max(0.0, coordinateX);
        configureUniformTestColumn(*columns, cellIndex, mantleTemperatureKelvin, mantleTemperatureKelvin,
                                   lithosphereThicknessMeters, 0.0, 0.0, 0.0);
        columns->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
        columns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
    }
    static_cast<void>(columnTectonics::detail::preparePlateDrivingForcesAndWarmStart(
        *columns, cellChunkSize, cellChunkCount, workspace, &workQueue));

    std::uint32_t testedFlankCells = 0U;
    std::uint32_t outwardFlankCells = 0U;
    double minimumOutwardForceNewtonsPerMeter = 1.0e30;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        if (normal.coordinateX <= 0.15 || normal.coordinateX >= 0.88) {
            continue;
        }
        // Tangent vector pointing away from the +X plume center along the sphere surface.
        const core::Vector3Double towardPlume{1.0, 0.0, 0.0};
        const core::Vector3Double tangentTowardPlume =
            core::subtractVectors(towardPlume, core::scaleVector(normal, core::computeDotProduct(towardPlume, normal)));
        const double tangentLength = core::computeVectorLength(tangentTowardPlume);
        if (!(tangentLength > 1.0e-6)) {
            continue;
        }
        const core::Vector3Double unitAwayFromPlume = core::scaleVector(tangentTowardPlume, -1.0 / tangentLength);
        const double outwardProjectionNewtons =
            core::computeDotProduct(workspace.baseRightHandSideNoSlab[cellIndex], unitAwayFromPlume);
        const double cellWidthMeters = std::sqrt(std::max(grid.cellAreasSquareMeters[cellIndex], 1.0));
        ++testedFlankCells;
        if (outwardProjectionNewtons > 0.0) {
            ++outwardFlankCells;
        }
        minimumOutwardForceNewtonsPerMeter =
            std::min(minimumOutwardForceNewtonsPerMeter, outwardProjectionNewtons / cellWidthMeters);
    }
    if (currentTest.verbose) {
        std::printf("  [plume-pascals-law] uniformForce=%.3e N, outwardFlanks=%u/%u, minOutward=%.3e N/m\n",
                    maximumUniformTemperatureForceNewtons, outwardFlankCells, testedFlankCells,
                    minimumOutwardForceNewtonsPerMeter);
    }
    requireSimulationCondition(failures,
                               testedFlankCells >= 100U && outwardFlankCells == testedFlankCells &&
                                   minimumOutwardForceNewtonsPerMeter > 0.0,
                               "Localized hot plume over thinned 15 km lid pushes 100% of thicker flank cells strictly "
                               "outward away from peak");
}

void checkMantleLocalConservationAndUnchokedPlumes(int& failures, core::WorkQueue& workQueue) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;

    // 1. Antipodal isolation: localized subducting trench cap at +X (with convergent plate motion strictly inside +X
    //    hemisphere) must cool the trench locally with exact < 1e-13 global energy conservation and zero antipodal
    //    Robin-Hood teleportation at -X.
    auto slabIsolationColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, slabIsolationColumns.has_value(),
                               "Antipodal slab isolation fixture initializes");
    if (slabIsolationColumns) {
        const auto& grid = *slabIsolationColumns->grid;
        const std::uint32_t cellCount = slabIsolationColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const bool insideTrenchCap = direction.coordinateX > 0.75;
            configureUniformTestColumn(*slabIsolationColumns, cellIndex, 285.0, baseTemperatureKelvin,
                                       insideTrenchCap ? 105'000.0 : 75'000.0, 7'000.0, 0.0, 0.0);
            slabIsolationColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] = insideTrenchCap ? 2.5e6 : 0.0;
            slabIsolationColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            slabIsolationColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            if (direction.coordinateX > 0.30) {
                const core::Vector3Double towardPole =
                    core::subtractVectors(core::Vector3Double{1.0, 0.0, 0.0}, direction);
                const core::Vector3Double tangent = core::subtractVectors(
                    towardPole, core::scaleVector(direction, core::computeDotProduct(towardPole, direction)));
                const double length = core::computeVectorLength(tangent);
                if (length > 1.0e-6) {
                    const double taper = std::clamp((direction.coordinateX - 0.30) / 0.35, 0.0, 1.0);
                    const auto velocity =
                        core::scaleVector(tangent, taper * (0.05 / chronology::secondsPerJulianYear) / length);
                    slabIsolationColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                        core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                    slabIsolationColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                        core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
                }
            }
        }
        slabIsolationColumns->core.temperatureKelvin = 3900.0;
        planetColumns::computeColumnIsostasy(*slabIsolationColumns);
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*slabIsolationColumns);
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto result = columnMantle::evolveColumnMantle(*slabIsolationColumns, tenMillionYears, {}, &workQueue);
        requireSimulationCondition(failures, result.has_value(), "Antipodal slab isolation mantle step succeeds");
        const auto afterBalance = planetColumns::computePlanetColumnBalance(*slabIsolationColumns);
        const double relativeEnergyDrift =
            std::abs(afterBalance.mantleInternalEnergyJoules - beforeBalance.mantleInternalEnergyJoules) /
            std::max(beforeBalance.mantleInternalEnergyJoules, 1.0);
        double trenchCapMeanDeltaKelvin = 0.0;
        double antipodeMaximumAbsoluteDeltaKelvin = 0.0;
        std::uint32_t trenchCapCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double deltaKelvin = slabIsolationColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin;
            if (grid.cellDirections[cellIndex].coordinateX > 0.75) {
                trenchCapMeanDeltaKelvin += deltaKelvin;
                ++trenchCapCount;
            }
            if (grid.cellDirections[cellIndex].coordinateX < -0.75) {
                antipodeMaximumAbsoluteDeltaKelvin =
                    std::max(antipodeMaximumAbsoluteDeltaKelvin, std::abs(deltaKelvin));
            }
        }
        trenchCapMeanDeltaKelvin /= static_cast<double>(std::max(trenchCapCount, 1U));
        if (currentTest.verbose) {
            std::printf("  [mantle-antipode-slab] trenchDelta=%+.3f K, antipodeMaxDelta=%.3e K, energyDrift=%.3e\n",
                        trenchCapMeanDeltaKelvin, antipodeMaximumAbsoluteDeltaKelvin, relativeEnergyDrift);
        }
        requireSimulationCondition(
            failures,
            relativeEnergyDrift < 1.0e-13 && trenchCapMeanDeltaKelvin < -0.5 &&
                antipodeMaximumAbsoluteDeltaKelvin < 2.0e-2 * std::abs(trenchCapMeanDeltaKelvin),
            "Local subducting slab cooling conserves energy < 1e-13 without antipodal Robin-Hood teleportation");
    }

    // 1b. Antipodal continental blanketing isolation: localized continental cap at +X warms locally and exchanges heat
    //     only with nearby oceanic margins (no global Robin-Hood antipodal cooling at -X).
    auto continentIsolationColumns = planetEvolution::initializePlanetColumns(parameters);
    if (continentIsolationColumns) {
        const auto& grid = *continentIsolationColumns->grid;
        const std::uint32_t cellCount = continentIsolationColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const bool insideContinentCap = grid.cellDirections[cellIndex].coordinateX > 0.85;
            configureUniformTestColumn(*continentIsolationColumns, cellIndex, 285.0, baseTemperatureKelvin,
                                       insideContinentCap ? 140'000.0 : 75'000.0, 7'000.0,
                                       insideContinentCap ? 35'000.0 : 0.0, insideContinentCap ? 90'000.0 : 0.0);
            continentIsolationColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            continentIsolationColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        continentIsolationColumns->core.temperatureKelvin = 3900.0;
        planetColumns::computeColumnIsostasy(*continentIsolationColumns);
        const auto beforeBalance = planetColumns::computePlanetColumnBalance(*continentIsolationColumns);
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto result =
            columnMantle::evolveColumnMantle(*continentIsolationColumns, tenMillionYears, {}, &workQueue);
        const auto afterBalance = planetColumns::computePlanetColumnBalance(*continentIsolationColumns);
        const double relativeEnergyDrift =
            std::abs(afterBalance.mantleInternalEnergyJoules - beforeBalance.mantleInternalEnergyJoules) /
            std::max(beforeBalance.mantleInternalEnergyJoules, 1.0);
        double continentMeanDeltaKelvin = 0.0;
        double antipodeMaximumAbsoluteDeltaKelvin = 0.0;
        std::uint32_t continentCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double deltaKelvin =
                continentIsolationColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin;
            if (grid.cellDirections[cellIndex].coordinateX > 0.85) {
                continentMeanDeltaKelvin += deltaKelvin;
                ++continentCount;
            }
            if (grid.cellDirections[cellIndex].coordinateX < -0.75) {
                antipodeMaximumAbsoluteDeltaKelvin =
                    std::max(antipodeMaximumAbsoluteDeltaKelvin, std::abs(deltaKelvin));
            }
        }
        continentMeanDeltaKelvin /= static_cast<double>(std::max(continentCount, 1U));
        if (currentTest.verbose) {
            std::printf("  [mantle-antipode-continent] continentDelta=%+.3f K, antipodeMaxDelta=%.3e K, "
                        "energyDrift=%.3e\n",
                        continentMeanDeltaKelvin, antipodeMaximumAbsoluteDeltaKelvin, relativeEnergyDrift);
        }
        requireSimulationCondition(
            failures,
            result.has_value() && relativeEnergyDrift < 1.0e-13 && continentMeanDeltaKelvin > 1.0 &&
                antipodeMaximumAbsoluteDeltaKelvin < 1.0e-2 * std::abs(continentMeanDeltaKelvin),
            "Local continental blanketing conserves energy < 1e-13 without antipodal Robin-Hood teleportation");
    }

    // 2. Unchoked open-ocean mantle plumes and medium-scale harmonic growth (l = 5, 6): open-ocean plumes seeded at
    //    +15 K under a 3900 K core must grow cleanly past +60 K (well above the +25 K decompression melting threshold
    //    and instead of choking at ~9 K) while conserving total mantle energy to < 1e-13.
    planetColumns::PlanetParameters levelFourParameters = parameters;
    levelFourParameters.subdivisionLevel = 4U;
    auto plumeColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, plumeColumns.has_value(), "Open-ocean plume L4 fixture initializes");
    if (plumeColumns) {
        const auto& grid = *plumeColumns->grid;
        const std::uint32_t cellCount = plumeColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        plumeColumns->core.temperatureKelvin = 3900.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double coordinateY = grid.cellDirections[cellIndex].coordinateY;
            const double initialTemperatureKelvin =
                baseTemperatureKelvin + 15.0 * evaluateLegendrePolynomial(4U, coordinateY);
            configureUniformTestColumn(*plumeColumns, cellIndex, 285.0, initialTemperatureKelvin, 70'000.0, 7'000.0,
                                       0.0, 0.0);
            plumeColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            plumeColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        const auto initialBalance = planetColumns::computePlanetColumnBalance(*plumeColumns);
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        for (std::uint32_t step = 0U; step < 12U; ++step) {
            const auto result = columnMantle::evolveColumnMantle(*plumeColumns, tenMillionYears, {}, &workQueue);
            requireSimulationCondition(failures, result.has_value(), "Open-ocean plume evolution step succeeds");
            if (!result) {
                return;
            }
        }
        const auto finalBalance = planetColumns::computePlanetColumnBalance(*plumeColumns);
        const double relativeEnergyDrift =
            std::abs(finalBalance.mantleInternalEnergyJoules - initialBalance.mantleInternalEnergyJoules) /
            std::max(initialBalance.mantleInternalEnergyJoules, 1.0);
        double weightedMeanTemperature = 0.0;
        double totalSolidAngle = 0.0;
        double maximumTemperature = 0.0;
        double minimumTemperature = 1.0e9;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double temperature = plumeColumns->mantleTemperatureKelvin[cellIndex];
            weightedMeanTemperature += grid.cellSolidAnglesSteradians[cellIndex] * temperature;
            totalSolidAngle += grid.cellSolidAnglesSteradians[cellIndex];
            maximumTemperature = std::max(maximumTemperature, temperature);
            minimumTemperature = std::min(minimumTemperature, temperature);
        }
        const double meanTemperature = weightedMeanTemperature / std::max(totalSolidAngle, 1.0e-12);
        const double peakPlumeExcessKelvin = maximumTemperature - meanTemperature;
        const double peakColdDeficitKelvin = meanTemperature - minimumTemperature;
        if (currentTest.verbose) {
            std::printf("  [unchoked-plumes 120 Myr L4] peakExcess=+%.1f K, coldDeficit=-%.1f K, energyDrift=%.3e\n",
                        peakPlumeExcessKelvin, peakColdDeficitKelvin, relativeEnergyDrift);
        }
        requireSimulationCondition(
            failures,
            peakPlumeExcessKelvin > 60.0 && peakPlumeExcessKelvin < 220.0 && peakColdDeficitKelvin > 40.0 &&
                peakColdDeficitKelvin < 260.0 && relativeEnergyDrift < 1.0e-13,
            "Open-ocean mantle plumes grow stably into +60..+220 K terrestrial regime without choking at 9 K");
    }

    // 3. Medium-scale plume harmonic degree l = 5 grows cleanly (not exclusively l = 2..3 global hemispheres).
    auto mediumModeColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
    if (mediumModeColumns) {
        const auto& grid = *mediumModeColumns->grid;
        const std::uint32_t cellCount = mediumModeColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        mediumModeColumns->core.temperatureKelvin = 3900.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double temperature =
                baseTemperatureKelvin +
                20.0 * evaluateLegendrePolynomial(5U, grid.cellDirections[cellIndex].coordinateY);
            configureUniformTestColumn(*mediumModeColumns, cellIndex, 285.0, temperature, 70'000.0, 7'000.0, 0.0, 0.0);
        }
        const auto projectDegreeFive = [&]() {
            double numerator = 0.0;
            double denominator = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double harmonic = evaluateLegendrePolynomial(5U, grid.cellDirections[cellIndex].coordinateY);
                const double weight = grid.cellSolidAnglesSteradians[cellIndex];
                numerator +=
                    weight * (mediumModeColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin) * harmonic;
                denominator += weight * harmonic * harmonic;
            }
            return numerator / std::max(denominator, 1.0e-30);
        };
        const double initialAmplitude = projectDegreeFive();
        const time::PhysicalInterval twentyMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto result = columnMantle::evolveColumnMantle(*mediumModeColumns, twentyMillionYears, {}, &workQueue);
        const double retentionDegreeFive = projectDegreeFive() / std::max(initialAmplitude, 1.0e-30);
        if (currentTest.verbose) {
            std::printf("  [mantle-medium-mode] l=5 20 Myr retention=%.4f\n", retentionDegreeFive);
        }
        requireSimulationCondition(failures, result.has_value() && retentionDegreeFive > 1.05,
                                   "Medium-scale l = 5 mantle plume mode grows cleanly under channel-scale Helmholtz");
    }

    // 4. Positivity limiter on a 3-cell chain (gross outgoing bound): when upstream donor cell 0 shrinks F_{0->1}
    //    because -F_net > 0.90 * E_0, middle cell 1 (whose net loss was <= 0.90 * E_1 before donor scaling) must
    //    never become negative, while preserving < 1e-13 global energy conservation.
    planetColumns::PlanetParameters levelTwoParameters = parameters;
    levelTwoParameters.subdivisionLevel = 2U;
    auto chainColumns = planetEvolution::initializePlanetColumns(levelTwoParameters);
    requireSimulationCondition(failures, chainColumns.has_value(), "3-cell chain positivity L2 fixture initializes");
    if (chainColumns) {
        const auto& chainGrid = *chainColumns->grid;
        const std::uint32_t chainCellCount = chainColumns->columnCount();
        const std::size_t chainEdgeCount = chainColumns->edgeCount();
        // Find a 3-cell chain (cell0 --edge01--> cell1 --edge12--> cell2) on the L2 Voronoi mesh.
        const std::uint32_t firstEdgeIndex = 0U;
        const std::uint32_t cellZero = chainGrid.edges[firstEdgeIndex].firstCellIndex;
        const std::uint32_t cellOne = chainGrid.edges[firstEdgeIndex].secondCellIndex;
        std::uint32_t secondEdgeIndex = 0U;
        std::uint32_t cellTwo = cellZero;
        for (std::uint8_t slot = 0U; slot < chainGrid.cellPolygonVertexCounts[cellOne]; ++slot) {
            const std::uint32_t candidateEdgeIndex = chainGrid.cellIncidentEdgeIndices[cellOne][slot];
            if (candidateEdgeIndex == firstEdgeIndex) {
                continue;
            }
            const auto& candidateEdge = chainGrid.edges[candidateEdgeIndex];
            const std::uint32_t neighbor = (candidateEdge.firstCellIndex == cellOne) ? candidateEdge.secondCellIndex
                                                                                     : candidateEdge.firstCellIndex;
            if (neighbor != cellZero) {
                secondEdgeIndex = candidateEdgeIndex;
                cellTwo = neighbor;
                break;
            }
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < chainCellCount; ++cellIndex) {
            chainColumns->mantleInternalEnergyJoules[cellIndex] = 1000.0;
        }
        chainColumns->mantleInternalEnergyJoules[cellZero] = 10.0;
        chainColumns->mantleInternalEnergyJoules[cellOne] = 100.0;
        chainColumns->mantleInternalEnergyJoules[cellTwo] = 1000.0;
        double initialTotalEnergy = 0.0;
        for (const double energy : chainColumns->mantleInternalEnergyJoules) {
            initialTotalEnergy += energy;
        }

        columnMantle::MantleAdvectionContext chainContext{};
        chainContext.cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(chainCellCount);
        chainContext.edgeChunkSize = planetColumns::chooseDeterministicEdgeChunkSize(chainEdgeCount);
        chainContext.cellChunkCount =
            planetColumns::computeDeterministicChunkCount(chainCellCount, chainContext.cellChunkSize);
        columnMantle::MantleTransportWorkspace chainWorkspace{};
        chainWorkspace.specificEnthalpyJoulesPerKilogram.assign(chainCellCount, 0.0);
        chainWorkspace.edgeEnergyFluxJoules.assign(chainEdgeCount, 0.0);
        // Orient fluxes cellZero -> cellOne (100 J) and cellOne -> cellTwo (190 J): before limiting, net delta on
        // cellOne is +100 - 190 = -90 J == 0.90 * E_1, while cellZero has -100 J > 9 J; net-flux limiting would leave
        // cellOne at 100 + 9 - 190 = -81 J < 0, whereas gross-outflow limiting keeps every cell >= 0.10 * E_i.
        const double firstOrientation = (chainGrid.edges[firstEdgeIndex].firstCellIndex == cellZero) ? 1.0 : -1.0;
        const double secondOrientation = (chainGrid.edges[secondEdgeIndex].firstCellIndex == cellOne) ? 1.0 : -1.0;
        chainWorkspace.edgeEnergyFluxJoules[firstEdgeIndex] = firstOrientation * 100.0;
        chainWorkspace.edgeEnergyFluxJoules[secondEdgeIndex] = secondOrientation * 190.0;

        columnMantle::detail::commitPositivityLimitedAntisymmetricEdgeEnergyFluxes(*chainColumns, chainContext,
                                                                                   chainWorkspace, &workQueue);
        double finalTotalEnergy = 0.0;
        double minimumFinalEnergy = 1.0e30;
        for (const double energy : chainColumns->mantleInternalEnergyJoules) {
            finalTotalEnergy += energy;
            minimumFinalEnergy = std::min(minimumFinalEnergy, energy);
        }
        const double chainRelativeDrift =
            std::abs(finalTotalEnergy - initialTotalEnergy) / std::max(initialTotalEnergy, 1.0);
        if (currentTest.verbose) {
            std::printf("  [mantle-positivity-chain] E0=%.2f E1=%.2f E2=%.2f minE=%.2f drift=%.3e\n",
                        chainColumns->mantleInternalEnergyJoules[cellZero],
                        chainColumns->mantleInternalEnergyJoules[cellOne],
                        chainColumns->mantleInternalEnergyJoules[cellTwo], minimumFinalEnergy, chainRelativeDrift);
        }
        requireSimulationCondition(
            failures,
            chainColumns->mantleInternalEnergyJoules[cellZero] >= 1.0 - 1.0e-12 &&
                chainColumns->mantleInternalEnergyJoules[cellOne] >= 10.0 - 1.0e-12 && minimumFinalEnergy >= 0.0 &&
                chainRelativeDrift < 1.0e-13,
            "Gross-outflow positivity limiter prevents negative energy on 3-cell donor chains with < 1e-13 drift");
    }

    // 5. End-to-end ultra-cold L2 2-step evolveColumnMantle stress check (verifies minE >= 0, no step-2 rejection,
    //    < 1e-13 energy conservation, and exact 1T == 4T bitwise parity).
    auto ultraColdColumns = planetEvolution::initializePlanetColumns(levelTwoParameters);
    requireSimulationCondition(failures, ultraColdColumns.has_value(), "Ultra-cold L2 mantle fixture initializes");
    if (ultraColdColumns) {
        const auto& coldGrid = *ultraColdColumns->grid;
        const std::uint32_t coldCellCount = ultraColdColumns->columnCount();
        ultraColdColumns->core.temperatureKelvin = 4200.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < coldCellCount; ++cellIndex) {
            const auto& direction = coldGrid.cellDirections[cellIndex];
            const double mantleTemperature = (direction.coordinateX > 0.0) ? 1850.0 : 120.0;
            configureUniformTestColumn(*ultraColdColumns, cellIndex, 80.0, mantleTemperature, 90'000.0, 7'000.0, 0.0,
                                       0.0);
            ultraColdColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
                (direction.coordinateX < -0.5) ? 3.0e6 : 0.0;
            const core::Vector3Double towardColdPole =
                core::subtractVectors(core::Vector3Double{-1.0, 0.0, 0.0}, direction);
            const core::Vector3Double tangent = core::subtractVectors(
                towardColdPole, core::scaleVector(direction, core::computeDotProduct(towardColdPole, direction)));
            const double length = core::computeVectorLength(tangent);
            if (length > 1.0e-6) {
                const auto velocity = core::scaleVector(tangent, (0.12 / chronology::secondsPerJulianYear) / length);
                ultraColdColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, coldGrid.cellEastTangents[cellIndex]);
                ultraColdColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, coldGrid.cellNorthTangents[cellIndex]);
            }
        }
        planetColumns::computeColumnIsostasy(*ultraColdColumns);
        auto ultraColdSingleThread = *ultraColdColumns;
        const auto initialBalance = planetColumns::computePlanetColumnBalance(*ultraColdColumns);
        const time::PhysicalInterval twentyMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto stepOneMulti =
            columnMantle::evolveColumnMantle(*ultraColdColumns, twentyMillionYears, {}, &workQueue);
        const auto stepTwoMulti =
            columnMantle::evolveColumnMantle(*ultraColdColumns, twentyMillionYears, {}, &workQueue);
        const auto stepOneSingle =
            columnMantle::evolveColumnMantle(ultraColdSingleThread, twentyMillionYears, {}, nullptr);
        const auto stepTwoSingle =
            columnMantle::evolveColumnMantle(ultraColdSingleThread, twentyMillionYears, {}, nullptr);
        const auto finalBalance = planetColumns::computePlanetColumnBalance(*ultraColdColumns);
        const double relativeDrift =
            std::abs(finalBalance.mantleInternalEnergyJoules - initialBalance.mantleInternalEnergyJoules) /
            std::max(initialBalance.mantleInternalEnergyJoules, 1.0);
        double minimumMantleEnergy = 1.0e99;
        double maximumParityDiff = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < coldCellCount; ++cellIndex) {
            minimumMantleEnergy =
                std::min(minimumMantleEnergy, ultraColdColumns->mantleInternalEnergyJoules[cellIndex]);
            maximumParityDiff =
                std::max(maximumParityDiff, std::abs(ultraColdColumns->mantleInternalEnergyJoules[cellIndex] -
                                                     ultraColdSingleThread.mantleInternalEnergyJoules[cellIndex]));
        }
        if (currentTest.verbose) {
            std::printf("  [mantle-ultracold-2step L2] minE=%.3e J, drift=%.3e, parityDiff=%.3e\n", minimumMantleEnergy,
                        relativeDrift, maximumParityDiff);
        }
        requireSimulationCondition(
            failures,
            stepOneMulti.has_value() && stepTwoMulti.has_value() && stepOneSingle.has_value() &&
                stepTwoSingle.has_value() && minimumMantleEnergy >= 0.0 && relativeDrift < 1.0e-13 &&
                maximumParityDiff == 0.0,
            "Ultra-cold 2-step L2 mantle evolution preserves E >= 0, < 1e-13 energy conservation, and 1T == 4T parity");
    }

    // 6. Rigid-body plate rotation invariance & passive divergent ridge invariance for local slab-return fluxes:
    //    heterogeneous slabPullLoad/H_L under pure rigid rotation or divergent ridge motion must produce zero
    //    spurious v_p . grad(alpha) heating/cooling (Killing-invariant convergence gate).
    auto rigidSlabColumns = planetEvolution::initializePlanetColumns(parameters);
    if (rigidSlabColumns) {
        const auto& grid = *rigidSlabColumns->grid;
        const std::uint32_t cellCount = rigidSlabColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        const core::Vector3Double rigidSpin{0.0, 0.0,
                                            (0.08 / chronology::secondsPerJulianYear) / grid.planetRadiusMeters};
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            const double lithosphereThickness = 35'000.0 + 85'000.0 * std::max(0.0, direction.coordinateX);
            configureUniformTestColumn(*rigidSlabColumns, cellIndex, 285.0, baseTemperatureKelvin, lithosphereThickness,
                                       7'000.0, 0.0, 0.0);
            rigidSlabColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
                (direction.coordinateX > 0.25) ? 3.0e6 : 0.0;
            const auto velocity =
                core::computeCrossProduct(rigidSpin, core::scaleVector(direction, grid.planetRadiusMeters));
            rigidSlabColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
            rigidSlabColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
        }
        rigidSlabColumns->core.temperatureKelvin = 3900.0;
        planetColumns::computeColumnIsostasy(*rigidSlabColumns);
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto rigidResult = columnMantle::evolveColumnMantle(*rigidSlabColumns, tenMillionYears, {}, &workQueue);
        double maximumRigidDeltaKelvin = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumRigidDeltaKelvin =
                std::max(maximumRigidDeltaKelvin,
                         std::abs(rigidSlabColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin));
        }
        if (currentTest.verbose) {
            std::printf("  [mantle-slab-rigid-rotation] maxAbsDeltaT=%.3e K\n", maximumRigidDeltaKelvin);
        }
        requireSimulationCondition(failures, rigidResult.has_value() && maximumRigidDeltaKelvin < 1.0e-12,
                                   "Heterogeneous slabPullLoad under rigid-body plate rotation preserves exact Killing "
                                   "invariance (< 1e-12 K)");
    }

    auto divergentRidgeColumns = planetEvolution::initializePlanetColumns(parameters);
    if (divergentRidgeColumns) {
        const auto& grid = *divergentRidgeColumns->grid;
        const std::uint32_t cellCount = divergentRidgeColumns->columnCount();
        constexpr double baseTemperatureKelvin = 1650.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            configureUniformTestColumn(*divergentRidgeColumns, cellIndex, 285.0, baseTemperatureKelvin, 75'000.0,
                                       7'000.0, 0.0, 0.0);
            divergentRidgeColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
                (direction.coordinateX > 0.40) ? 2.5e6 : 0.0;
            // Uniform 6 cm/yr radial outflow from +X ridge across the sphere: strictly divergent (div v_p > 0)
            // everywhere on x > 0 (where slabPullLoad > 0) and slabPullLoad == 0 on x <= 0 where flow converges.
            const core::Vector3Double awayFromRidge =
                core::subtractVectors(direction, core::Vector3Double{1.0, 0.0, 0.0});
            const core::Vector3Double tangent = core::subtractVectors(
                awayFromRidge, core::scaleVector(direction, core::computeDotProduct(awayFromRidge, direction)));
            const double length = core::computeVectorLength(tangent);
            if (length > 1.0e-6) {
                const auto velocity = core::scaleVector(tangent, (0.06 / chronology::secondsPerJulianYear) / length);
                divergentRidgeColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, grid.cellEastTangents[cellIndex]);
                divergentRidgeColumns->plateVelocityNorthMetersPerSecond[cellIndex] =
                    core::computeDotProduct(velocity, grid.cellNorthTangents[cellIndex]);
            }
        }
        divergentRidgeColumns->core.temperatureKelvin = 3900.0;
        planetColumns::computeColumnIsostasy(*divergentRidgeColumns);
        const time::PhysicalInterval tenMillionYears{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto ridgeResult =
            columnMantle::evolveColumnMantle(*divergentRidgeColumns, tenMillionYears, {}, &workQueue);
        double maximumRidgeHeatingDeltaKelvin = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (grid.cellDirections[cellIndex].coordinateX > 0.65) {
                maximumRidgeHeatingDeltaKelvin = std::max(
                    maximumRidgeHeatingDeltaKelvin,
                    std::abs(divergentRidgeColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin));
            }
        }
        if (currentTest.verbose) {
            std::printf("  [mantle-slab-passive-ridge] maxRidgeAbsDeltaT=%.3e K\n", maximumRidgeHeatingDeltaKelvin);
        }
        requireSimulationCondition(
            failures, ridgeResult.has_value() && maximumRidgeHeatingDeltaKelvin < 1.0e-12,
            "Passive divergent ridge with nonzero flank slabPullLoad produces zero phantom slab heating (< 1e-12 K)");
    }
}

void checkExactDiscreteTransformShearStrainRate(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 4U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Transform shear strain rate L4 fixture initializes");
    if (!columns) {
        return;
    }

    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const double planetRadiusMeters = grid.planetRadiusMeters;
    const auto geometry = columnTectonics::acquireStaticStrainRateGeometry(grid);

    // 1. Exact Killing invariance (< 1e-25) under oblique rigid-body rotation with heterogeneous damage.
    const core::Vector3Double obliqueSpin{1.5e-15, -2.3e-15, 3.1e-15};
    std::vector<core::Vector3Double> rigidVelocities(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rigidVelocities[cellIndex] = core::computeCrossProduct(
            obliqueSpin, core::scaleVector(grid.cellDirections[cellIndex], planetRadiusMeters));
    }
    std::vector<double> heterogeneousDamage(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        heterogeneousDamage[edgeIndex] = (edgeIndex % 3U == 0U) ? 0.999 : 0.15 * static_cast<double>(edgeIndex % 4U);
    }
    std::vector<columnTectonics::CellVelocityGradient2D> rigidGradients;
    columnTectonics::computeIntactWeightedCellVelocityGradientsPerSecond(grid, rigidVelocities, heterogeneousDamage,
                                                                         rigidGradients, nullptr, geometry.get());
    double maximumRigidStrainRate = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        maximumRigidStrainRate =
            std::max(maximumRigidStrainRate, columnTectonics::computeKillingInvariantEdgeStrainRatePerSecond(
                                                 grid, edgeIndex, rigidVelocities, rigidGradients, 0.0));
    }
    requireSimulationNear(failures, "Symmetric edge shear strain rate preserves exact Killing invariance < 1e-25",
                          maximumRigidStrainRate, 0.0, 1.0e-25, "1/s");

    // 2. Uniform continuum simple shear at equator: v_E = k * R * y, v_N = 0 -> isotropic edge invariant
    //    sqrt(eps_nn^2 + eps_nt^2) == exact 0.5 * k across ALL equatorial edge orientations!
    constexpr double simpleShearRatePerSecond = 4.0e-15;
    std::vector<core::Vector3Double> simpleShearVelocities(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double velocityEast =
            simpleShearRatePerSecond * planetRadiusMeters * grid.cellDirections[cellIndex].coordinateY;
        simpleShearVelocities[cellIndex] = core::scaleVector(grid.cellEastTangents[cellIndex], velocityEast);
    }
    std::vector<double> zeroDamage(edgeCount, 0.0);
    std::vector<columnTectonics::CellVelocityGradient2D> simpleShearGradients;
    columnTectonics::computeIntactWeightedCellVelocityGradientsPerSecond(grid, simpleShearVelocities, zeroDamage,
                                                                         simpleShearGradients, nullptr, geometry.get());
    double maximumSimpleShearRelativeError = 0.0;
    std::uint32_t simpleShearSamples = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const auto& firstDirection = grid.cellDirections[edge.firstCellIndex];
        const auto& secondDirection = grid.cellDirections[edge.secondCellIndex];
        if (std::abs(firstDirection.coordinateY) > 0.08 || std::abs(secondDirection.coordinateY) > 0.08) {
            continue;
        }
        const auto& entry = geometry->edgeShearEntries[edgeIndex];
        const double normalStrainRate =
            std::abs(
                core::computeDotProduct(simpleShearVelocities[edge.firstCellIndex], entry.outwardTangentFromFirst) +
                core::computeDotProduct(simpleShearVelocities[edge.secondCellIndex], entry.outwardTangentFromSecond)) *
            entry.inverseCenterDistanceMeters;
        const double computedShear = columnTectonics::computeKillingInvariantEdgeStrainRatePerSecond(
            grid, edgeIndex, simpleShearVelocities, simpleShearGradients, normalStrainRate);
        const double expectedShear = 0.5 * simpleShearRatePerSecond;
        maximumSimpleShearRelativeError =
            std::max(maximumSimpleShearRelativeError, std::abs(computedShear - expectedShear) / expectedShear);
        ++simpleShearSamples;
    }

    // 3. Damaged discrete rigid-plate transform fault separating two oppositely rotating hemispheres across equator:
    //    must report exact symmetric shear strain rate 0.5 * |dv_t / dx| (eliminating the 2.0x overestimate!), while
    //    rigid plate interiors remain strain-free (< 1e-25) and fault-adjacent intact edges have < 1e-4 leakage.
    const core::Vector3Double northHemisphereSpin{0.0, 3.0e-15, 0.0};
    const core::Vector3Double southHemisphereSpin{0.0, -3.0e-15, 0.0};
    std::vector<core::Vector3Double> transformVelocities(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& normal = grid.cellDirections[cellIndex];
        const auto& spin = (normal.coordinateY >= 0.0) ? northHemisphereSpin : southHemisphereSpin;
        transformVelocities[cellIndex] = core::computeCrossProduct(spin, core::scaleVector(normal, planetRadiusMeters));
    }
    std::vector<double> faultDamage(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                    (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
        faultDamage[edgeIndex] = crossesEquator ? 0.999 : 0.0;
    }
    std::vector<columnTectonics::CellVelocityGradient2D> transformGradients;
    columnTectonics::computeIntactWeightedCellVelocityGradientsPerSecond(grid, transformVelocities, faultDamage,
                                                                         transformGradients, nullptr, geometry.get());
    double maximumFaultRatioError = 0.0;
    double maximumFaultStrainRate = 0.0;
    double maximumDeepInteriorStrain = 0.0;
    double maximumFaultAdjacentIntactStrain = 0.0;
    std::uint32_t testedFaultEdges = 0U;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double computedShear = columnTectonics::computeKillingInvariantEdgeStrainRatePerSecond(
            grid, edgeIndex, transformVelocities, transformGradients, 0.0);
        if (faultDamage[edgeIndex] > 0.5) {
            const auto& entry = geometry->edgeShearEntries[edgeIndex];
            const core::Vector3Double velocityDifference = core::subtractVectors(
                transformVelocities[edge.secondCellIndex], transformVelocities[edge.firstCellIndex]);
            const double rawEngineeringShear =
                std::abs(core::computeDotProduct(velocityDifference, entry.scaledEdgeTangentUnit));
            if (rawEngineeringShear > 1.0e-15) {
                const double ratioToEngineeringShear = computedShear / rawEngineeringShear;
                maximumFaultRatioError = std::max(maximumFaultRatioError, std::abs(ratioToEngineeringShear - 0.5));
                maximumFaultStrainRate = std::max(maximumFaultStrainRate, computedShear);
                ++testedFaultEdges;
            }
        } else if (std::abs(grid.cellDirections[edge.firstCellIndex].coordinateY) > 0.15 &&
                   std::abs(grid.cellDirections[edge.secondCellIndex].coordinateY) > 0.15) {
            maximumDeepInteriorStrain = std::max(maximumDeepInteriorStrain, computedShear);
        } else {
            maximumFaultAdjacentIntactStrain = std::max(maximumFaultAdjacentIntactStrain, computedShear);
        }
    }
    if (currentTest.verbose) {
        std::printf("  [discrete-transform-shear] simpleErr=%.4f (n=%u), faultRatioErrFrom0.5=%.4f (n=%u), "
                    "deepInterior=%.3e, adjacentIntact=%.3e\n",
                    maximumSimpleShearRelativeError, simpleShearSamples, maximumFaultRatioError, testedFaultEdges,
                    maximumDeepInteriorStrain, maximumFaultAdjacentIntactStrain);
    }
    requireSimulationCondition(failures, simpleShearSamples >= 20U && maximumSimpleShearRelativeError < 0.03,
                               "Uniform continuum simple shear matches exact 0.5 * gamma_dot isotropically");
    requireSimulationCondition(failures, testedFaultEdges >= 20U && maximumFaultRatioError < 0.02,
                               "Damaged discrete transform fault matches exact 0.5 * |dv/dx| (no 2.0x overestimate)");
    requireSimulationNear(failures, "Intact rigid-plate interiors away from fault stay strain-free < 1e-25",
                          maximumDeepInteriorStrain, 0.0, 1.0e-25, "1/s");
    requireSimulationCondition(failures, maximumFaultAdjacentIntactStrain < 1.0e-4 * maximumFaultStrainRate,
                               "Fault-adjacent intact edges have < 1e-4 strain leakage across damaged transform");
}

void checkSmoothSubductionPolarityAndIntraOceanicSuction(int& failures) {
    // 1. Continuous subduction polarity across the old 1e5 kg/m^2 threshold without sign flip.
    const core::Vector3Double tangentFirst{1.0, 0.0, 0.0};
    const core::Vector3Double tangentSecond{-1.0, 0.0, 0.0};
    const core::Vector3Double zeroMantle{0.0, 0.0, 0.0};
    constexpr double fixedSecondLoad = 2.40e6;
    double previousPolarity = 0.0;
    double maximumStepJump = 0.0;
    double maximumAntisymmetryError = 0.0;
    for (int sampleIndex = 0; sampleIndex <= 100; ++sampleIndex) {
        const double firstLoad = 2.45e6 + static_cast<double>(sampleIndex) * 1.0e3; // crosses 2.50e6 (diff == 1e5)
        const double forwardPolarity = columnTectonics::detail::computeSignedFaceSubductionPolarity(
            firstLoad, fixedSecondLoad, -4000.0, -4500.0, zeroMantle, zeroMantle, tangentFirst, tangentSecond);
        const double reversePolarity = columnTectonics::detail::computeSignedFaceSubductionPolarity(
            fixedSecondLoad, firstLoad, -4500.0, -4000.0, zeroMantle, zeroMantle, tangentSecond, tangentFirst);
        maximumAntisymmetryError = std::max(maximumAntisymmetryError, std::abs(forwardPolarity + reversePolarity));
        if (sampleIndex > 0) {
            maximumStepJump = std::max(maximumStepJump, std::abs(forwardPolarity - previousPolarity));
        }
        previousPolarity = forwardPolarity;
    }
    if (currentTest.verbose) {
        std::printf("  [smooth-subduction-polarity] maxStepJump=%.4e, maxAntisymErr=%.3e\n", maximumStepJump,
                    maximumAntisymmetryError);
    }
    requireSimulationNear(failures, "Smooth subduction polarity preserves exact antisymmetry", maximumAntisymmetryError,
                          0.0, 1.0e-15, "");
    requireSimulationCondition(failures, maximumStepJump < 0.02,
                               "Subduction polarity transitions smoothly across |load1 - load2| = 1e5 kg/m^2");

    // 2. Intra-oceanic overriding plate (H_f == 0, H_L = 55 km) receives nonzero trenchward slab suction.
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 3U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Intra-oceanic suction fixture initializes");
    if (!columns) {
        return;
    }
    const auto& grid = *columns->grid;
    for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
        configureUniformTestColumn(*columns, cellIndex, 270.0, 1650.0, 95'000.0, 7'000.0, 0.0, 0.0);
        columns->brittleDamage[cellIndex] = 0.0;
        columns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
        columns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        columns->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
        columns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
    }
    const auto& trenchEdge = grid.edges[0U];
    const std::uint32_t overridingOceanCell = trenchEdge.firstCellIndex;
    const std::uint32_t subductingOceanCell = trenchEdge.secondCellIndex;
    configureUniformTestColumn(*columns, overridingOceanCell, 270.0, 1650.0, 55'000.0, 7'000.0, 0.0, 0.0);
    columns->brittleDamage[overridingOceanCell] = 0.99;
    columns->brittleDamage[subductingOceanCell] = 0.99;
    planetColumns::computeColumnIsostasy(*columns);

    const double convergentSpeed = 0.04 / chronology::secondsPerJulianYear;
    const auto& towardSubducting = trenchEdge.outwardTangentFromFirst;
    columns->plateVelocityEastMetersPerSecond[overridingOceanCell] =
        convergentSpeed * core::computeDotProduct(towardSubducting, grid.cellEastTangents[overridingOceanCell]);
    columns->plateVelocityNorthMetersPerSecond[overridingOceanCell] =
        convergentSpeed * core::computeDotProduct(towardSubducting, grid.cellNorthTangents[overridingOceanCell]);

    std::vector<core::Vector3Double> slabForces;
    double maximumSlabLoad = 0.0;
    columnTectonics::computeSlabPullForces(*columns, slabForces, maximumSlabLoad);
    const double intraOceanicSuctionNewtons =
        core::computeDotProduct(slabForces[overridingOceanCell], towardSubducting);
    if (currentTest.verbose) {
        std::printf("  [intra-oceanic-suction] H_f=0 H_L=55 km suction=%.3e N\n", intraOceanicSuctionNewtons);
    }
    requireSimulationCondition(
        failures, intraOceanicSuctionNewtons > 1.0e15,
        "Intra-oceanic overriding plate (H_f == 0, H_L = 55 km) receives physical trench suction");
}

void checkSharpPlateLocalizationAndSecularConsistency(int& failures, core::WorkQueue& workQueue) {
    // 1. Sharp plate localization at 6-10 cm/yr on L5: a damaged equatorial boundary transmits stress strictly below
    //    intact oceanic yield, keeping oceanic plate interiors rigid with zero interior plastic yielding.
    planetColumns::PlanetParameters parameters{};
    parameters.subdivisionLevel = 5U;
    parameters.seed = 0U;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Sharp plate localization L5 fixture initializes");
    if (!columns) {
        return;
    }
    const auto& grid = *columns->grid;
    const std::uint32_t cellCount = columns->columnCount();
    const std::size_t edgeCount = columns->edgeCount();
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        configureUniformTestColumn(*columns, cellIndex, 285.0, 1650.0, 85'000.0, 7'000.0, 0.0, 0.0);
        columns->brittleDamage[cellIndex] = 0.0;
        const double hemisphereSign = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
        columns->mantleVelocityEastMetersPerSecond[cellIndex] =
            hemisphereSign * (0.045 / chronology::secondsPerJulianYear);
        columns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
    }
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        if ((grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
            (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0)) {
            columns->brittleDamage[edge.firstCellIndex] = 0.99;
            columns->brittleDamage[edge.secondCellIndex] = 0.99;
        }
    }
    planetColumns::computeColumnIsostasy(*columns);

    std::vector<core::Vector3Double> zeroSlabForces(cellCount, core::Vector3Double{});
    const auto solved = columnTectonics::solveThinViscousSheetPlateVelocity(
        *columns, zeroSlabForces, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);

    double maximumFaultSlipMetersPerSecond = 0.0;
    double maximumFaultStressPascals = 0.0;
    double maximumInteriorStrainRate = 0.0;
    double maximumInteriorPlasticStrainRate = 0.0;
    double maximumFaultStrainRate = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double firstY = grid.cellDirections[edge.firstCellIndex].coordinateY;
        const double secondY = grid.cellDirections[edge.secondCellIndex].coordinateY;
        const bool crossesEquator = (firstY >= 0.0) != (secondY >= 0.0);
        if (crossesEquator) {
            const auto velocityDifference =
                core::subtractVectors(solved.plateVelocity3dMetersPerSecond[edge.secondCellIndex],
                                      solved.plateVelocity3dMetersPerSecond[edge.firstCellIndex]);
            maximumFaultSlipMetersPerSecond =
                std::max(maximumFaultSlipMetersPerSecond, core::computeVectorLength(velocityDifference));
            maximumFaultStressPascals =
                std::max(maximumFaultStressPascals, solved.edgeEffectiveStressPascals[edgeIndex]);
            maximumFaultStrainRate =
                std::max(maximumFaultStrainRate, solved.edgeTectonicStrainRatePerSecond[edgeIndex]);
        } else if (std::abs(firstY) > 0.25 && std::abs(secondY) > 0.25) {
            maximumInteriorStrainRate =
                std::max(maximumInteriorStrainRate, solved.edgeTectonicStrainRatePerSecond[edgeIndex]);
            maximumInteriorPlasticStrainRate =
                std::max(maximumInteriorPlasticStrainRate, solved.edgePlasticStrainRatePerSecond[edgeIndex]);
        }
    }
    // Analytical intact oceanic yield at 85 km, T_s = 285 K, T_m = 1650 K (~14.5 MPa).
    constexpr double intactOceanicYieldReferencePascals = 14.0e6;
    const double maximumFaultSlipCentimetersPerYear =
        maximumFaultSlipMetersPerSecond * chronology::secondsPerJulianYear * 100.0;
    if (currentTest.verbose) {
        std::printf("  [sharp-localization L5] slip=%.2f cm/yr, faultStress=%.2f MPa, faultEps=%.3e, "
                    "interiorEps=%.3e, interiorPlastic=%.3e, iters=%u\n",
                    maximumFaultSlipCentimetersPerYear, maximumFaultStressPascals * 1.0e-6, maximumFaultStrainRate,
                    maximumInteriorStrainRate, maximumInteriorPlasticStrainRate, solved.solverIterations);
    }
    requireSimulationCondition(
        failures,
        solved.finalLinearRelativeResidual <= 2.0e-4 && maximumFaultSlipCentimetersPerYear >= 6.0 &&
            maximumFaultStressPascals < 0.5 * intactOceanicYieldReferencePascals &&
            maximumInteriorPlasticStrainRate == 0.0 && maximumInteriorStrainRate < 0.05 * maximumFaultStrainRate,
        "Damaged boundary slipping at >= 6 cm/yr transmits stress < 50% of intact yield and keeps interiors rigid");

    // 2. Archean shear-zone root healing temperature bound at T_BDT (873 K): scars persist over 5 Myr instead of
    //    erasing in 0.2 Myr at T_m = 1950 K.
    planetColumns::PlanetParameters levelThreeParameters = parameters;
    levelThreeParameters.subdivisionLevel = 3U;
    auto archeanColumns = planetEvolution::initializePlanetColumns(levelThreeParameters);
    if (archeanColumns) {
        for (std::uint32_t cellIndex = 0U; cellIndex < archeanColumns->columnCount(); ++cellIndex) {
            configureUniformTestColumn(*archeanColumns, cellIndex, 300.0, 1950.0, 60'000.0, 7'000.0, 0.0, 0.0);
            archeanColumns->brittleDamage[cellIndex] = 0.0;
        }
        archeanColumns->brittleDamage[0U] = 0.85;
        std::vector<double> zeroPlasticStrain(archeanColumns->edgeCount(), 0.0);
        columnTectonics::updateAdvectedPlateDamage(*archeanColumns, zeroPlasticStrain,
                                                   5.0e6 * chronology::secondsPerJulianYear, &workQueue);
        if (currentTest.verbose) {
            std::printf("  [archean-healing-memory] T_m=1950 K 5 Myr damage retention: 0.85 -> %.4f\n",
                        archeanColumns->brittleDamage[0U]);
        }
        requireSimulationCondition(
            failures, archeanColumns->brittleDamage[0U] > 0.70 && archeanColumns->brittleDamage[0U] < 0.85,
            "Archean brittle shear-zone root temperature bound at T_BDT preserves boundary scars over 5 Myr");

        // 3. Sub-decadal (dt <= 10 yr) secular kinematics enforces actual yield check: damaged edges below yield have
        //    exact 0.0 plastic strain rate (no unguarded sub-yield damage accumulation).
        const auto& levelThreeGrid = *archeanColumns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < archeanColumns->columnCount(); ++cellIndex) {
            configureUniformTestColumn(*archeanColumns, cellIndex, 285.0, 1650.0, 85'000.0, 7'000.0, 0.0, 0.0);
            archeanColumns->brittleDamage[cellIndex] = 0.50;
            const double signY = (levelThreeGrid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
            archeanColumns->plateVelocityEastMetersPerSecond[cellIndex] =
                signY * (0.0002 / chronology::secondsPerJulianYear); // tiny sub-yield velocity
            archeanColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        columnTectonics::PlateVelocitySolveOutput secularOutput{};
        columnTectonics::detail::evaluateCommittedSecularPlateKinematics(*archeanColumns, secularOutput, &workQueue);
        double maximumSubYieldPlasticRate = 0.0;
        for (const double rate : secularOutput.edgePlasticStrainRatePerSecond) {
            maximumSubYieldPlasticRate = std::max(maximumSubYieldPlasticRate, rate);
        }
        requireSimulationCondition(
            failures, maximumSubYieldPlasticRate == 0.0,
            "Sub-decadal secular plate kinematics produces exact 0.0 plastic strain below yield");
    }

    // 4. Drag-weighted NNR force-balance consistency and speed bound on a heterogeneous-temperature sphere:
    //    pre-solve torque projection and post-solve NNR projection must agree to machine precision (< 1e-12) so
    //    the committed velocity satisfies the solved drag-weighted torque balance without frame mismatch.
    planetColumns::PlanetParameters levelFourParameters = parameters;
    levelFourParameters.subdivisionLevel = 4U;
    auto noNetRotationColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
    if (noNetRotationColumns) {
        const auto& levelFourGrid = *noNetRotationColumns->grid;
        const std::uint32_t levelFourCellCount = noNetRotationColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCellCount; ++cellIndex) {
            const auto& direction = levelFourGrid.cellDirections[cellIndex];
            const double mantleTemperature = 1600.0 + 180.0 * direction.coordinateX; // strong lateral drag contrast
            configureUniformTestColumn(*noNetRotationColumns, cellIndex, 285.0, mantleTemperature, 80'000.0, 7'000.0,
                                       0.0, 0.0);
            noNetRotationColumns->mantleVelocityEastMetersPerSecond[cellIndex] =
                (0.06 / chronology::secondsPerJulianYear) * (0.5 + direction.coordinateY);
            noNetRotationColumns->mantleVelocityNorthMetersPerSecond[cellIndex] =
                (0.03 / chronology::secondsPerJulianYear) * direction.coordinateZ;
        }
        planetColumns::computeColumnIsostasy(*noNetRotationColumns);
        std::vector<core::Vector3Double> zeroSlab(levelFourCellCount, core::Vector3Double{});
        const auto noNetRotationSolved = columnTectonics::solveThinViscousSheetPlateVelocity(
            *noNetRotationColumns, zeroSlab, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);

        const std::size_t cellChunkSize = planetColumns::chooseDeterministicColumnChunkSize(levelFourCellCount);
        const std::size_t cellChunkCount =
            planetColumns::computeDeterministicChunkCount(levelFourCellCount, cellChunkSize);
        columnTectonics::PlateVelocityWorkspace dragCheckWorkspace{};
        static_cast<void>(columnTectonics::detail::preparePlateDrivingForcesAndWarmStart(
            *noNetRotationColumns, cellChunkSize, cellChunkCount, dragCheckWorkspace, &workQueue));

        core::Vector3Double dragWeightedNetTorque{};
        double totalDragSpeedScale = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < levelFourCellCount; ++cellIndex) {
            const double drag = dragCheckWorkspace.cellDragStiffness[cellIndex];
            const auto& velocity = noNetRotationSolved.plateVelocity3dMetersPerSecond[cellIndex];
            dragWeightedNetTorque = core::addVectors(
                dragWeightedNetTorque,
                core::scaleVector(core::computeCrossProduct(levelFourGrid.cellDirections[cellIndex], velocity), drag));
            totalDragSpeedScale += drag * core::computeVectorLength(velocity);
        }
        const double relativeDragTorqueResidual =
            core::computeVectorLength(dragWeightedNetTorque) / std::max(totalDragSpeedScale, 1.0e-30);
        if (currentTest.verbose) {
            std::printf("  [drag-weighted-nnr L4] relativeTorqueResidual=%.3e, maxSpeed=%.2f cm/yr\n",
                        relativeDragTorqueResidual,
                        noNetRotationSolved.maximumPlateSpeedMetersPerSecond * chronology::secondsPerJulianYear *
                            100.0);
        }
        requireSimulationCondition(
            failures,
            noNetRotationSolved.finalLinearRelativeResidual <= 2.0e-4 && relativeDragTorqueResidual < 1.0e-12 &&
                noNetRotationSolved.maximumPlateSpeedMetersPerSecond <=
                    columnTectonics::maximumNumericalPlateSpeedMetersPerSecond * (1.0 + 1.0e-12),
            "Committed plate velocity satisfies drag-weighted NNR torque balance (< 1e-12) and speed bound");
    }

    // 5. Small localized ~50-edge rift on L5 activates 3-DOF rigid-plate AMG promptly and converges <= 2e-4.
    auto smallRiftColumns = planetEvolution::initializePlanetColumns(parameters);
    if (smallRiftColumns) {
        const auto& riftGrid = *smallRiftColumns->grid;
        const std::uint32_t riftCellCount = smallRiftColumns->columnCount();
        const std::size_t riftEdgeCount = smallRiftColumns->edgeCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < riftCellCount; ++cellIndex) {
            const double hemisphereSign = (riftGrid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
            configureUniformTestColumn(*smallRiftColumns, cellIndex, 285.0, 1650.0, 95'000.0, 7'000.0, 30'000.0,
                                       60'000.0);
            smallRiftColumns->brittleDamage[cellIndex] = 0.0;
            smallRiftColumns->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
            smallRiftColumns->mantleVelocityNorthMetersPerSecond[cellIndex] =
                hemisphereSign * (0.04 / chronology::secondsPerJulianYear);
        }
        std::uint32_t damagedRiftEdges = 0U;
        for (std::size_t edgeIndex = 0U; edgeIndex < riftEdgeCount; ++edgeIndex) {
            const auto& edge = riftGrid.edges[edgeIndex];
            const auto& firstDirection = riftGrid.cellDirections[edge.firstCellIndex];
            const auto& secondDirection = riftGrid.cellDirections[edge.secondCellIndex];
            if ((firstDirection.coordinateY >= 0.0) != (secondDirection.coordinateY >= 0.0) &&
                firstDirection.coordinateX > 0.72 && secondDirection.coordinateX > 0.72) {
                smallRiftColumns->brittleDamage[edge.firstCellIndex] = 0.99;
                smallRiftColumns->brittleDamage[edge.secondCellIndex] = 0.99;
                ++damagedRiftEdges;
            }
        }
        planetColumns::computeColumnIsostasy(*smallRiftColumns);
        std::vector<core::Vector3Double> zeroSlab(riftCellCount, core::Vector3Double{});
        const auto riftSolved = columnTectonics::solveThinViscousSheetPlateVelocity(
            *smallRiftColumns, zeroSlab, 1.0e6 * chronology::secondsPerJulianYear, &workQueue);
        if (currentTest.verbose) {
            std::printf("  [small-rift-amg L5] riftEdges=%u, linearResidual=%.3e, iters=%u\n", damagedRiftEdges,
                        riftSolved.finalLinearRelativeResidual, riftSolved.solverIterations);
        }
        requireSimulationCondition(
            failures,
            damagedRiftEdges >= 24U && damagedRiftEdges < 120U && riftSolved.finalLinearRelativeResidual <= 2.0e-4 &&
                riftSolved.solverIterations <= 120U,
            "Small 24-120 edge continental rift on L5 activates rigid-plate AMG promptly and converges <= 2e-4");
    }
}

} // namespace

int runColumnMantleAndPlatePhysicsCoreTests() {
    int failures = 0;
    core::WorkQueue workQueue(4U);
    checkPlumePascalsLawAndOutwardPush(failures, workQueue);
    checkMantleLocalConservationAndUnchokedPlumes(failures, workQueue);
    checkExactDiscreteTransformShearStrainRate(failures);
    checkSmoothSubductionPolarityAndIntraOceanicSuction(failures);
    checkSharpPlateLocalizationAndSecularConsistency(failures, workQueue);
    return failures;
}

} // namespace derivean::simulation::test
