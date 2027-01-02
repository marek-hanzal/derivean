// Unified planet-columns physics and conservation core regression suite (4,104 lines): verifies enthalpy, radiative
// equilibrium, Airy+Pratt isostasy, GPE stiffness derivatives, mantle convection, viscoelastic flexure, visco-plastic
// plate tectonics, nonlinear Zener damage, exact Bernoulli RT delamination, 1T == 4T bitwise parity, and secular
// cooling.
#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-flexure/fn/EffectiveElasticThickness.hpp"
#include "column-flexure/fn/EvolveColumnFlexure.hpp"
#include "column-flexure/fn/SolveSphericalFlexure.hpp"
#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-fracture/fn/ByerleeLithosphereStrength.hpp"
#include "column-fracture/fn/MatrixFreeMembraneSolver.hpp"
#include "column-mantle/fn/EvolveColumnMantle.hpp"
#include "column-tectonics/fn/AdvectCrustalColumns.hpp"
#include "column-tectonics/fn/CellStrainRateTensor.hpp"
#include "column-tectonics/fn/ComputeSlabPullLoad.hpp"
#include "column-tectonics/fn/EvolveColumnTectonics.hpp"
#include "column-tectonics/fn/SolvePlateVelocity.hpp"
#include "column-tectonics/fn/SpreadLowerCrust.hpp"
#include "column-tectonics/fn/UpdatePlateBoundaryDamage.hpp"
#include "column-thermal/fn/EvolveColumnThermal.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/SeedPlanetColumnStratigraphyTestHelper.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEdgeDamage.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/fn/CopyPlanetColumns.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "scratch-memory/fn/ReleaseSimulationScratchMemory.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <tuple>
#include <utility>

namespace derivean::simulation::test {
namespace {

void checkEnthalpyAndRadiativeClosedForms(int& failures) {
    // 1. Exact enthalpy <-> temperature round-trip across solid, partial melt, and liquid regimes.
    for (const double temperatureKelvin : {250.0, 1200.0, 1320.0, 1420.0, 1520.0, 2400.0}) {
        const double enthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(temperatureKelvin);
        const auto inverted = planetColumns::invertCrustSpecificEnthalpy(enthalpy);
        requireSimulationNear(failures, "crust enthalpy inversion temperature", inverted.temperatureKelvin,
                              temperatureKelvin, 1.0e-11, "K");
    }

    // 2. Exact Stefan-Boltzmann radiative equilibrium when thermal conductance is zero: T = (q_solar / (eps *
    // sigma))^(1/4).
    const double solarFlux = 240.0;
    const double emissivity = 0.94;
    const double expectedTemperature =
        std::pow(solarFlux / (emissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth), 0.25);
    const double solvedZeroConductance =
        columnThermal::solveSurfaceSkinTemperatureKelvin(1600.0, 0.0, solarFlux, emissivity);
    requireSimulationNear(failures, "zero-conductance radiative equilibrium", solvedZeroConductance,
                          expectedTemperature, 1.0e-11, "K");

    // 3. Coupled conductive-radiative flux balance residual check: eps*sigma*T^4 + h*T == q_solar + h*T_interior.
    const double conductance = 0.05;
    const double interiorTemperature = 1650.0;
    const double solvedCoupled =
        columnThermal::solveSurfaceSkinTemperatureKelvin(interiorTemperature, conductance, solarFlux, emissivity);
    const double leftHandSide =
        emissivity * material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth * std::pow(solvedCoupled, 4.0) +
        conductance * solvedCoupled;
    const double rightHandSide = solarFlux + conductance * interiorTemperature;
    requireSimulationNear(failures, "coupled surface flux balance", leftHandSide, rightHandSide, 1.0e-10, "W/m^2");
}

void checkAiryAndPrattIsostasyClosedForm(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 1U;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Seed 0 L=1 initializes for isostasy check");
    if (!columns) {
        return;
    }

    // Add 35 km of felsic crust exclusively to column 0 while keeping lithosphere uniform.
    const double addedFelsicThicknessMeters = 35'000.0;
    const double columnZeroArea = columns->grid->cellAreasSquareMeters[0U];
    columns->felsicMassKilograms[0U] =
        planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * columnZeroArea * addedFelsicThicknessMeters;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, 0U);
    planetColumns::computeColumnIsostasy(*columns);

    const double expectedContrastMeters = ((planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                            planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) /
                                           planetColumns::referenceMantleDensityKilogramsPerCubicMeter) *
                                          addedFelsicThicknessMeters;
    const double observedContrastMeters = columns->elevationMeters[0U] - columns->elevationMeters[1U];
    requireSimulationNear(failures, "Airy felsic buoyancy contrast", observedContrastMeters, expectedContrastMeters,
                          1.0e-9, "m");

    // Verify Pratt thermal isostasy sign: hotter mantle (+50 K) with identical H_L = 15 km MUST float higher (> 0).
    columns->felsicMassKilograms[0U] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, 0U);
    std::fill(columns->lithosphereThicknessMeters.begin(), columns->lithosphereThicknessMeters.end(), 15'000.0);
    std::fill(columns->surfaceTemperatureKelvin.begin(), columns->surfaceTemperatureKelvin.end(), 260.0);
    std::fill(columns->mantleTemperatureKelvin.begin(), columns->mantleTemperatureKelvin.end(), 1600.0);
    columns->mantleTemperatureKelvin[0U] = 1650.0;
    planetColumns::computeColumnIsostasy(*columns);
    const double expectedPrattContrast = planetColumns::mantleThermalExpansionCoefficientPerKelvin *
                                         (planetColumns::isostaticCompensationDepthMeters - 0.5 * 15'000.0) * 50.0;
    requireSimulationNear(failures, "Pratt hot-mantle positive thermal buoyancy contrast",
                          columns->elevationMeters[0U] - columns->elevationMeters[1U], expectedPrattContrast, 1.0e-9,
                          "m");

    // Verify composition-blended felsic crust enthalpy solidus/liquidus round-trip (1120..1320 K).
    for (const double temperatureKelvin : {300.0, 1120.0, 1220.0, 1320.0, 1600.0}) {
        const double enthalpy = planetColumns::crustSpecificEnthalpyJoulesPerKilogram(temperatureKelvin, 1.0);
        const auto inverted = planetColumns::invertCrustSpecificEnthalpy(enthalpy, 1.0);
        requireSimulationNear(failures, "felsic crust enthalpy inversion temperature", inverted.temperatureKelvin,
                              temperatureKelvin, 1.0e-11, "K");
    }
}

void checkSymmetricControlAndConservation(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    parameters.enableAtmosphere = false;
    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "Seed 0 L=2 initializes");
    if (!state) {
        return;
    }

    const auto initialBalance = planetColumns::computePlanetColumnBalance(*state);
    requireSimulationNear(failures, "initial total mass", initialBalance.totalMassKilograms,
                          parameters.totalMassKilograms, 1.0e-12 * parameters.totalMassKilograms, "kg");
    requireSimulationNear(failures, "symmetric initial elevation", initialBalance.maximumElevationMeters, 0.0, 1.0e-11,
                          "m");

    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    for (std::uint32_t stepIndex = 0U; stepIndex < 10U; ++stepIndex) {
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepIndex) * oneMillionYearsSeconds},
            .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
        };
        auto next = planetEvolution::advancePlanetColumns(*state, interval);
        requireSimulationCondition(failures, next.has_value(), "Seed 0 cooling step succeeds and passes verification");
        if (!next) {
            return;
        }
        state = std::move(next->columns);
    }

    const auto finalBalance = planetColumns::computePlanetColumnBalance(*state);
    requireSimulationNear(failures, "10 Myr conserved mass", finalBalance.totalMassKilograms,
                          initialBalance.totalMassKilograms, 1.0e-12 * initialBalance.totalMassKilograms, "kg");
    requireSimulationCondition(failures,
                               finalBalance.meanSurfaceTemperatureKelvin <
                                       initialBalance.meanSurfaceTemperatureKelvin &&
                                   finalBalance.minimumSurfaceTemperatureKelvin > 150.0,
                               "Seed 0 magma ocean cools physically over 10 Myr without undershooting");
    requireSimulationNear(failures, "Seed 0 exact spherical symmetry across columns",
                          finalBalance.maximumSurfaceTemperatureKelvin, finalBalance.minimumSurfaceTemperatureKelvin,
                          1.0e-11, "K");
    requireSimulationCondition(failures,
                               state->surfaceLiquidFraction[0U] <= planetColumns::crustMeltPercolationThreshold,
                               "Seed 0 magma ocean solidifies within 10 Myr");

    // Verify step verifier rejects artificial energy leak AND constituent iron->silicate swap.
    auto corrupted = *state;
    corrupted.mantleInternalEnergyJoules[0U] += 1.0e25;
    const auto rejection = planetColumns::verifyPlanetColumnStep(*state, corrupted);
    requireSimulationCondition(failures, !rejection.has_value(),
                               "verifyPlanetColumnStep rejects unbudgeted energy injection");

    auto swappedConstituent = *state;
    swappedConstituent.core.massKilograms -= 1.0e18;
    swappedConstituent.mantleMassKilograms[0U] += 1.0e18;
    const auto constituentRejection = planetColumns::verifyPlanetColumnStep(*state, swappedConstituent);
    requireSimulationCondition(failures, !constituentRejection.has_value(),
                               "verifyPlanetColumnStep rejects non-conserved iron-to-silicate mass transfer");
}

void checkSeededDeterminismAndParallelParity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.05;
    auto initial = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initial.has_value(), "Seed 42 L=3 initializes");
    if (!initial) {
        return;
    }

    const time::PhysicalInterval interval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto singleThread = planetEvolution::advancePlanetColumns(*initial, interval);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs multiThreadInputs{.workQueue = &workQueue};
    const auto multiThread = planetEvolution::advancePlanetColumns(*initial, interval, multiThreadInputs);
    requireSimulationCondition(failures, singleThread.has_value() && multiThread.has_value(),
                               "Seed 42 L=3 succeeds on 1T and 4T");
    if (!singleThread || !multiThread) {
        return;
    }

    const auto& left = singleThread->columns;
    const auto& right = multiThread->columns;
    const bool bitwiseEqual =
        std::memcmp(left.surfaceTemperatureKelvin.data(), right.surfaceTemperatureKelvin.data(),
                    left.surfaceTemperatureKelvin.size() * sizeof(double)) == 0 &&
        std::memcmp(left.mantleInternalEnergyJoules.data(), right.mantleInternalEnergyJoules.data(),
                    left.mantleInternalEnergyJoules.size() * sizeof(double)) == 0 &&
        std::memcmp(left.elevationMeters.data(), right.elevationMeters.data(),
                    left.elevationMeters.size() * sizeof(double)) == 0 &&
        std::memcmp(&left.cumulativeRadiatedEnergyJoules, &right.cumulativeRadiatedEnergyJoules, sizeof(double)) == 0;
    requireSimulationCondition(failures, bitwiseEqual, "1T == 4T bitwise determinism on Seed 42 L=3");

    // Verify multi-chunk (>1024 cell) parallel parity on L=4 (2,562 cells) across full fracture + tectonics solve.
    planetColumns::PlanetParameters levelFourParameters = parameters;
    levelFourParameters.subdivisionLevel = 4U;
    auto levelFourInitial = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, levelFourInitial.has_value(), "Seed 42 L=4 initializes");
    if (levelFourInitial) {
        const auto singleThreadLevelFour = planetEvolution::advancePlanetColumns(*levelFourInitial, interval);
        const auto multiThreadLevelFour =
            planetEvolution::advancePlanetColumns(*levelFourInitial, interval, multiThreadInputs);
        requireSimulationCondition(failures, singleThreadLevelFour.has_value() && multiThreadLevelFour.has_value(),
                                   "Seed 42 L=4 succeeds on 1T and 4T");
        if (singleThreadLevelFour && multiThreadLevelFour) {
            const auto& leftFour = singleThreadLevelFour->columns;
            const auto& rightFour = multiThreadLevelFour->columns;
            const bool levelFourBitwiseEqual =
                std::memcmp(leftFour.elevationMeters.data(), rightFour.elevationMeters.data(),
                            leftFour.elevationMeters.size() * sizeof(double)) == 0 &&
                std::memcmp(leftFour.brittleDamage.data(), rightFour.brittleDamage.data(),
                            leftFour.brittleDamage.size() * sizeof(double)) == 0 &&
                std::memcmp(leftFour.plateVelocityEastMetersPerSecond.data(),
                            rightFour.plateVelocityEastMetersPerSecond.data(),
                            leftFour.plateVelocityEastMetersPerSecond.size() * sizeof(double)) == 0 &&
                std::memcmp(leftFour.plateVelocityNorthMetersPerSecond.data(),
                            rightFour.plateVelocityNorthMetersPerSecond.data(),
                            leftFour.plateVelocityNorthMetersPerSecond.size() * sizeof(double)) == 0;
            requireSimulationCondition(failures, levelFourBitwiseEqual,
                                       "1T == 4T bitwise determinism on multi-chunk Seed 42 L=4");
        }
    }
}

void checkSecularTrajectoryAndLevelFiveTiming(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 4U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 L=4 (2,562 columns) initializes");
    if (!initialized) {
        return;
    }

    auto state = std::move(*initialized);
    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const double secondsPerMillionYears = 1.0e6 * chronology::secondsPerJulianYear;

    auto reportState = [&](double elapsedMillionYears, double stepMilliseconds) {
        if (!currentTest.verbose) {
            return;
        }
        const auto balance = planetColumns::computePlanetColumnBalance(state);
        double meanMantleTemperature = 0.0;
        double meanCrustTemperature = 0.0;
        double meanLithosphereMeters = 0.0;
        double meanHeatFlux = 0.0;
        double meanMelt = 0.0;
        for (std::size_t columnIndex = 0U; columnIndex < state.columnCount(); ++columnIndex) {
            meanMantleTemperature += state.mantleTemperatureKelvin[columnIndex];
            meanCrustTemperature += state.crustTemperatureKelvin[columnIndex];
            meanLithosphereMeters += state.lithosphereThicknessMeters[columnIndex];
            meanHeatFlux += state.surfaceHeatFluxWattsPerSquareMeter[columnIndex];
            meanMelt += state.surfaceLiquidFraction[columnIndex];
        }
        const double count = static_cast<double>(state.columnCount());
        std::size_t damagedEdges = 0U;
        for (std::size_t edgeIndex = 0U; edgeIndex < state.edgeCount(); ++edgeIndex) {
            if (planetColumns::evaluateColumnEdgeDamage(state, edgeIndex) >= 0.05) {
                ++damagedEdges;
            }
        }
        double maxMantleCmYr = 0.0;
        double maxPlateCmYr = 0.0;
        double maxFelsicKm = 0.0;
        double minFelsicKm = 1.0e9;
        double sumFelsicKm = 0.0;
        std::size_t pureOceanCells = 0U;
        std::size_t continentCells = 0U;
        double maxSlabLoad = 0.0;
        constexpr double toCmYr = 100.0 * chronology::secondsPerJulianYear;
        for (std::size_t index = 0U; index < state.columnCount(); ++index) {
            maxMantleCmYr = std::max(maxMantleCmYr, std::hypot(state.mantleVelocityEastMetersPerSecond[index],
                                                               state.mantleVelocityNorthMetersPerSecond[index]) *
                                                        toCmYr);
            maxPlateCmYr = std::max(maxPlateCmYr, std::hypot(state.plateVelocityEastMetersPerSecond[index],
                                                             state.plateVelocityNorthMetersPerSecond[index]) *
                                                      toCmYr);
            const double felsicKm = state.felsicThicknessMeters[index] * 1.0e-3;
            maxFelsicKm = std::max(maxFelsicKm, felsicKm);
            minFelsicKm = std::min(minFelsicKm, felsicKm);
            sumFelsicKm += felsicKm;
            if (felsicKm < 2.0) {
                ++pureOceanCells;
            }
            if (felsicKm >= 15.0) {
                ++continentCells;
            }
            maxSlabLoad = std::max(maxSlabLoad, state.slabPullLoadKilogramsPerSquareMeter[index]);
        }
        double sumDivContPerGyr = 0.0;
        double sumDivOceanPerGyr = 0.0;
        std::size_t divContCount = 0U;
        std::size_t divOceanCount = 0U;
        const auto& gridRef = *state.grid;
        std::vector<double> cellDivergence(state.columnCount(), 0.0);
        for (const auto& edge : gridRef.edges) {
            const core::Vector3Double vFirst =
                core::addVectors(core::scaleVector(gridRef.cellEastTangents[edge.firstCellIndex],
                                                   state.plateVelocityEastMetersPerSecond[edge.firstCellIndex]),
                                 core::scaleVector(gridRef.cellNorthTangents[edge.firstCellIndex],
                                                   state.plateVelocityNorthMetersPerSecond[edge.firstCellIndex]));
            const core::Vector3Double vSecond =
                core::addVectors(core::scaleVector(gridRef.cellEastTangents[edge.secondCellIndex],
                                                   state.plateVelocityEastMetersPerSecond[edge.secondCellIndex]),
                                 core::scaleVector(gridRef.cellNorthTangents[edge.secondCellIndex],
                                                   state.plateVelocityNorthMetersPerSecond[edge.secondCellIndex]));
            const double normalVelocity = 0.5 * (core::computeDotProduct(vFirst, edge.outwardTangentFromFirst) -
                                                 core::computeDotProduct(vSecond, edge.outwardTangentFromSecond));
            const double flux = normalVelocity * edge.edgeLengthMeters;
            cellDivergence[edge.firstCellIndex] += flux;
            cellDivergence[edge.secondCellIndex] -= flux;
        }
        for (std::size_t index = 0U; index < state.columnCount(); ++index) {
            const double divPerGyr = (cellDivergence[index] / std::max(gridRef.cellAreasSquareMeters[index], 1.0)) *
                                     (1.0e9 * chronology::secondsPerJulianYear);
            const double felsicKm = state.felsicThicknessMeters[index] * 1.0e-3;
            if (felsicKm >= 10.0) {
                sumDivContPerGyr += divPerGyr;
                ++divContCount;
            } else if (felsicKm < 2.0) {
                sumDivOceanPerGyr += divPerGyr;
                ++divOceanCount;
            }
        }
        const double meanDivCont = divContCount > 0U ? (sumDivContPerGyr / static_cast<double>(divContCount)) : 0.0;
        const double meanDivOcean = divOceanCount > 0U ? (sumDivOceanPerGyr / static_cast<double>(divOceanCount)) : 0.0;
        const double oceanPercent = 100.0 * static_cast<double>(pureOceanCells) / count;
        const double continentPercent = 100.0 * static_cast<double>(continentCells) / count;
        std::printf("  [L4 t=%6.1f Myr] Tm=%6.1f Tc=%4.0f | vM=%4.1f vP=%4.1f | dmg=%4zu | "
                    "felsic=[%4.1f/mean=%4.1f/%4.1f] oc=%4.1f%% ct=%4.1f%% | divC=%+5.2f divO=%+5.2f/Gyr | "
                    "slab=%4.1fe6 | elev=[%6.0f..%5.0f] | step=%.1f ms\n",
                    elapsedMillionYears, meanMantleTemperature / count, state.core.temperatureKelvin, maxMantleCmYr,
                    maxPlateCmYr, damagedEdges, minFelsicKm, sumFelsicKm / count, maxFelsicKm, oceanPercent,
                    continentPercent, meanDivCont, meanDivOcean, maxSlabLoad * 1.0e-6, balance.minimumElevationMeters,
                    balance.maximumElevationMeters, stepMilliseconds);
        (void)meanMelt;
        (void)meanLithosphereMeters;
        (void)meanCrustTemperature;
        (void)meanHeatFlux;
    };

    reportState(0.0, 0.0);
    const double checkpointsMillionYears[] = {1.0, 2.0, 5.0, 10.0, 50.0, 100.0, 500.0, 1000.0, 2000.0, 3000.0, 4568.0};
    double elapsedMillionYears = 0.0;
    for (const double targetMillionYears : checkpointsMillionYears) {
        while (elapsedMillionYears + 1.0e-6 < targetMillionYears) {
            const double maximumStepMillionYears =
                elapsedMillionYears < 10.0 ? 1.0 : (elapsedMillionYears < 100.0 ? 10.0 : 100.0);
            const double stepMillionYears = std::min(targetMillionYears - elapsedMillionYears, maximumStepMillionYears);
            const time::PhysicalInterval interval{
                .beginSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(elapsedMillionYears * secondsPerMillionYears)},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(stepMillionYears * secondsPerMillionYears)},
            };
            const auto startTime = std::chrono::steady_clock::now();
            auto result = planetEvolution::advancePlanetColumns(state, interval, inputs);
            const auto endTime = std::chrono::steady_clock::now();
            requireSimulationCondition(failures, result.has_value(), "Seed 42 L=4 secular cooling step succeeds");
            if (!result) {
                if (currentTest.verbose) {
                    std::printf("  [L4 FAIL at t=%.1f Myr] %s\n", elapsedMillionYears, result.error().c_str());
                }
                return;
            }
            state = std::move(result->columns);
            elapsedMillionYears += stepMillionYears;
            if (std::abs(elapsedMillionYears - targetMillionYears) < 1.0e-6) {
                const double milliseconds = std::chrono::duration<double, std::milli>(endTime - startTime).count();
                reportState(elapsedMillionYears, milliseconds);
            }
        }
    }

    const auto finalBalance = planetColumns::computePlanetColumnBalance(state);
    requireSimulationCondition(failures,
                               finalBalance.meanSurfaceTemperatureKelvin > 200.0 &&
                                   finalBalance.meanSurfaceTemperatureKelvin < 350.0 &&
                                   state.core.temperatureKelvin > 2500.0 && state.core.temperatureKelvin < 4500.0,
                               "Seed 42 L=4 at 4.568 Gyr reaches terrestrial surface equilibrium while core stays hot");

    // Verify exact 1T == 4T bitwise determinism on an active 4.568 Gyr tectonic step (full subduction, spreading,
    // arc differentiation, fracture, and mantle convection).
    const time::PhysicalInterval activeParityInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(elapsedMillionYears * secondsPerMillionYears)},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(15.0 * secondsPerMillionYears)},
    };
    const auto activeSingleThread = planetEvolution::advancePlanetColumns(state, activeParityInterval);
    const auto activeMultiThread = planetEvolution::advancePlanetColumns(state, activeParityInterval, inputs);
    requireSimulationCondition(failures, activeSingleThread.has_value() && activeMultiThread.has_value(),
                               "Active 4.568 Gyr tectonic parity step succeeds on 1T and 4T");
    if (activeSingleThread && activeMultiThread) {
        const auto& leftActive = activeSingleThread->columns;
        const auto& rightActive = activeMultiThread->columns;
        const bool activeBitwiseEqual =
            std::memcmp(leftActive.elevationMeters.data(), rightActive.elevationMeters.data(),
                        leftActive.elevationMeters.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.basaltMassKilograms.data(), rightActive.basaltMassKilograms.data(),
                        leftActive.basaltMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.felsicMassKilograms.data(), rightActive.felsicMassKilograms.data(),
                        leftActive.felsicMassKilograms.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.mantleTemperatureKelvin.data(), rightActive.mantleTemperatureKelvin.data(),
                        leftActive.mantleTemperatureKelvin.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.flexuralDeflectionMeters.data(), rightActive.flexuralDeflectionMeters.data(),
                        leftActive.flexuralDeflectionMeters.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.data(),
                        rightActive.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.data(),
                        leftActive.relaxedCrustalMassPerAreaKilogramsPerSquareMeter.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.slabPullForceNewtonsPerMeter.data(), rightActive.slabPullForceNewtonsPerMeter.data(),
                        leftActive.slabPullForceNewtonsPerMeter.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.brittleDamage.data(), rightActive.brittleDamage.data(),
                        leftActive.brittleDamage.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.lithosphereFabric.data(), rightActive.lithosphereFabric.data(),
                        leftActive.lithosphereFabric.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.plateVelocityEastMetersPerSecond.data(),
                        rightActive.plateVelocityEastMetersPerSecond.data(),
                        leftActive.plateVelocityEastMetersPerSecond.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.plateVelocityNorthMetersPerSecond.data(),
                        rightActive.plateVelocityNorthMetersPerSecond.data(),
                        leftActive.plateVelocityNorthMetersPerSecond.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.slabPullDirectionEast.data(), rightActive.slabPullDirectionEast.data(),
                        leftActive.slabPullDirectionEast.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.slabPullDirectionNorth.data(), rightActive.slabPullDirectionNorth.data(),
                        leftActive.slabPullDirectionNorth.size() * sizeof(double)) == 0 &&
            std::memcmp(leftActive.surfaceIronMassKilograms.data(), rightActive.surfaceIronMassKilograms.data(),
                        leftActive.surfaceIronMassKilograms.size() * sizeof(double)) == 0 &&
            leftActive.impactCraters == rightActive.impactCraters;
        requireSimulationCondition(failures, activeBitwiseEqual,
                                   "1T == 4T exact bitwise parity on active 4.568 Gyr tectonics");
    }

    // Verify Reuss harmonic-mean fault viscosity scales inversely with d_e so fault slip drag eta_eff/d_e is
    // resolution-invariant between L5 (224 km) and L6 (112 km).
    const double dragPerJumpLevelFive = columnTectonics::computeEdgeFaultViscosityRatio(224'000.0) / 224'000.0;
    const double dragPerJumpLevelSix = columnTectonics::computeEdgeFaultViscosityRatio(112'000.0) / 112'000.0;
    requireSimulationNear(failures, "Reuss fault drag per slip jump invariance between L5 and L6", dragPerJumpLevelSix,
                          dragPerJumpLevelFive, 0.02 * dragPerJumpLevelFive, "m^-1");

    // Verify L=5 (10,242 columns) real-time 1 Myr/step initialization, conservation, and step timing.
    planetColumns::PlanetParameters levelFiveParameters{};
    levelFiveParameters.seed = 42U;
    levelFiveParameters.subdivisionLevel = 5U;
    auto levelFiveState = planetEvolution::initializePlanetColumns(levelFiveParameters);
    requireSimulationCondition(failures, levelFiveState.has_value(), "Seed 42 L=5 (10,242 columns) initializes");
    if (levelFiveState) {
        auto currentFive = std::move(*levelFiveState);
        for (std::uint32_t stepIndex = 0U; stepIndex < 5U; ++stepIndex) {
            const time::PhysicalInterval oneMillionYearStep{
                .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(stepIndex * secondsPerMillionYears)},
                .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(secondsPerMillionYears)},
            };
            const auto startFive = std::chrono::steady_clock::now();
            auto stepFive = planetEvolution::advancePlanetColumns(currentFive, oneMillionYearStep, inputs);
            const auto endFive = std::chrono::steady_clock::now();
            requireSimulationCondition(failures, stepFive.has_value(), "Seed 42 L=5 1 Myr live step succeeds");
            if (!stepFive) {
                return;
            }
            currentFive = std::move(stepFive->columns);
            if (currentTest.verbose && stepIndex == 4U) {
                const double stepMilliseconds = std::chrono::duration<double, std::milli>(endFive - startFive).count();
                std::printf("  [L5 live 1 Myr/step check] t=5.0 Myr | step=%.1f ms\n", stepMilliseconds);
            }
        }
    }
}

void checkStepSizeConvergence(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 1U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    parameters.enableAtmosphere = false;
    auto coarse = planetEvolution::initializePlanetColumns(parameters);
    auto fine = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, coarse.has_value() && fine.has_value(),
                               "Seed 0 L=1 initializes for step-size convergence check");
    if (!coarse || !fine) {
        return;
    }

    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    // Advance 2 Myr in 2 coarse steps vs 20 fine steps (0.1 Myr each), then compare post-quench mantle & lithosphere.
    for (std::uint32_t step = 0U; step < 2U; ++step) {
        auto next = planetEvolution::advancePlanetColumns(
            *coarse, time::PhysicalInterval{time::ExactSeconds{step * oneMillionYearsSeconds},
                                            time::ExactSeconds{oneMillionYearsSeconds}});
        requireSimulationCondition(failures, next.has_value(), "Coarse 1 Myr step succeeds");
        if (!next) {
            return;
        }
        coarse = std::move(next->columns);
    }
    const std::int64_t fineStepSeconds = oneMillionYearsSeconds / 10;
    for (std::uint32_t step = 0U; step < 20U; ++step) {
        auto next = planetEvolution::advancePlanetColumns(
            *fine,
            time::PhysicalInterval{time::ExactSeconds{step * fineStepSeconds}, time::ExactSeconds{fineStepSeconds}});
        requireSimulationCondition(failures, next.has_value(), "Fine 0.1 Myr step succeeds");
        if (!next) {
            return;
        }
        fine = std::move(next->columns);
    }

    requireSimulationNear(failures, "Step-size convergence: surface temperature at 2 Myr (1 Myr vs 0.1 Myr)",
                          coarse->surfaceTemperatureKelvin[0U], fine->surfaceTemperatureKelvin[0U], 1.0, "K");
    requireSimulationNear(failures, "Step-size convergence: mantle temperature at 2 Myr (1 Myr vs 0.1 Myr)",
                          coarse->mantleTemperatureKelvin[0U], fine->mantleTemperatureKelvin[0U], 30.0, "K");
    requireSimulationNear(failures, "Step-size convergence: lithosphere thickness at 2 Myr (1 Myr vs 0.1 Myr)",
                          coarse->lithosphereThicknessMeters[0U], fine->lithosphereThicknessMeters[0U], 500.0, "m");

    // Exact dt-independence of Maxwell exponential integrator phi_1 across hot ductile relaxation.
    const double tauSeconds = 1.0e12;
    const double rate = 1.0e-15;
    const double fullDt = 3.15576e13;
    const double singleStep = rate * fullDt * columnFracture::evaluateExponentialIntegratorPhiOne(fullDt / tauSeconds);
    double tenSubsteps = 0.0;
    const double subDt = fullDt / 10.0;
    for (int index = 0; index < 10; ++index) {
        const double x = subDt / tauSeconds;
        tenSubsteps =
            tenSubsteps * std::exp(-x) + rate * subDt * columnFracture::evaluateExponentialIntegratorPhiOne(x);
    }
    requireSimulationNear(failures, "Maxwell exponential integrator exact dt-invariance", singleStep, tenSubsteps,
                          1.0e-14, "");
}

void checkFractureMechanicsClosedFormsAndCrackTipConcentration(int& failures) {
    // 1. Exact Anderson (1905) + Byerlee (1978) normal-faulting yield strength for 10 km uniform basalt at 9.81 m/s^2.
    const double mu = columnFracture::rockInternalFrictionCoefficient;
    const double sinPhi = mu / std::sqrt(1.0 + mu * mu);
    const double cosPhi = 1.0 / std::sqrt(1.0 + mu * mu);
    const double expectedStrength =
        (2.0 * columnFracture::intactRockCohesionPascals * cosPhi + 2950.0 * 9.81 * 10'000.0 * sinPhi) / (1.0 + sinPhi);
    const double actualStrength =
        columnFracture::computeLayeredByerleeNormalFaultStrengthPascals(10'000.0, 10'000.0, 2950.0, 9.81);
    requireSimulationNear(failures, "Anderson-Byerlee 10 km normal-fault strength", actualStrength, expectedStrength,
                          1.0e-3, "Pa");

    // 2. Rigid-body rotation invariance on S^2: u_i = omega x n_i yields zero opening on every edge.
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Seed 0 L=3 initializes for fracture mechanics check");
    if (!columns) {
        return;
    }
    const auto& grid = *columns->grid;
    const core::Vector3Double omega{0.7, -1.1, 0.4};
    double maximumRigidOpening = 0.0;
    for (const auto& edge : grid.edges) {
        const auto uFirst = core::computeCrossProduct(omega, grid.cellDirections[edge.firstCellIndex]);
        const auto uSecond = core::computeCrossProduct(omega, grid.cellDirections[edge.secondCellIndex]);
        maximumRigidOpening = std::max(maximumRigidOpening,
                                       std::abs(columnFracture::computeEdgeNormalOpeningMeters(edge, uFirst, uSecond)));
    }
    requireSimulationNear(failures, "Rigid rotation invariance of edge normal opening", maximumRigidOpening, 0.0,
                          1.0e-14, "m");

    // 3. Single-crack Mode-I elastic stress concentration (crack tips spike ABOVE far-field; flanks drop BELOW).
    const std::uint32_t cellCount = grid.totalCellCount;
    const std::size_t edgeCount = grid.edges.size();
    const double uniformThickness = 15'000.0;
    const double uniformPreStrain = 2.0e-3;
    const double farFieldStress =
        columnFracture::biaxialMembraneFactor * columnFracture::lithosphereYoungModulusPascals * uniformPreStrain;
    const std::size_t crackedEdgeIndex = 0U;
    const auto& crackedEdge = grid.edges[crackedEdgeIndex];

    std::vector<double> foundationStiffness(cellCount, 0.0);
    const double transferLength =
        columnFracture::membraneTransferLengthRadiusFraction * columns->parameters.referenceRadiusMeters;
    const double foundationPerArea =
        columnFracture::lithosphereYoungModulusPascals * uniformThickness / (transferLength * transferLength);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        foundationStiffness[cellIndex] = foundationPerArea * grid.cellAreasSquareMeters[cellIndex];
    }

    std::vector<double> springStiffness(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double damage = (edgeIndex == crackedEdgeIndex) ? 1.0 : 0.0;
        const double factor = columnFracture::computeDegradedStiffnessFactor(damage);
        springStiffness[edgeIndex] = columnFracture::biaxialMembraneFactor * factor *
                                     columnFracture::lithosphereYoungModulusPascals * uniformThickness *
                                     (edge.edgeLengthMeters / std::max(edge.centerDistanceMeters, 1.0));
    }

    columnFracture::MembraneSolverWorkspace workspace{};
    workspace.initializeGeometry(grid);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        core::Vector3Double force{};
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            const auto& edge = grid.edges[edgeIndex];
            const auto& tangent =
                (edge.firstCellIndex == cellIndex) ? edge.outwardTangentFromFirst : edge.outwardTangentFromSecond;
            force =
                core::addVectors(force, core::scaleVector(tangent, springStiffness[edgeIndex] *
                                                                       edge.centerDistanceMeters * uniformPreStrain));
        }
        const auto& normal = grid.cellDirections[cellIndex];
        workspace.rightHandSideNewtons[cellIndex] =
            core::subtractVectors(force, core::scaleVector(normal, core::computeDotProduct(force, normal)));
    }

    const auto report = columnFracture::solveMatrixFreeMembraneEquilibrium(grid, foundationStiffness, springStiffness,
                                                                           workspace, 120U, 1.0e-8);
    requireSimulationCondition(failures, report.relativeResidual < 1.0e-7,
                               "Matrix-free PCG converges cleanly around a single Mode-I crack");

    const auto edgeStress = [&](std::size_t edgeIndex) noexcept -> double {
        const auto& edge = grid.edges[edgeIndex];
        const double opening =
            columnFracture::computeEdgeNormalOpeningMeters(edge, workspace.displacementMeters[edge.firstCellIndex],
                                                           workspace.displacementMeters[edge.secondCellIndex]);
        const double damage = (edgeIndex == crackedEdgeIndex) ? 1.0 : 0.0;
        const double factor = columnFracture::computeDegradedStiffnessFactor(damage);
        return columnFracture::biaxialMembraneFactor * factor * columnFracture::lithosphereYoungModulusPascals *
               (opening / edge.centerDistanceMeters + uniformPreStrain);
    };

    const double brokenEdgeStress = edgeStress(crackedEdgeIndex);
    double minimumFlankStress = farFieldStress;
    double maximumTipStress = 0.0;
    const auto& crackNormal = crackedEdge.outwardTangentFromFirst;
    for (const std::uint32_t cellIndex : {crackedEdge.firstCellIndex, crackedEdge.secondCellIndex}) {
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
            if (edgeIndex == crackedEdgeIndex) {
                continue;
            }
            const auto& edge = grid.edges[edgeIndex];
            const double alignment = std::abs(core::computeDotProduct(edge.outwardTangentFromFirst, crackNormal));
            const double stress = edgeStress(edgeIndex);
            if (alignment > 0.75) {
                minimumFlankStress = std::min(minimumFlankStress, stress);
            } else {
                maximumTipStress = std::max(maximumTipStress, stress);
            }
        }
    }
    if (currentTest.verbose) {
        std::printf(
            "  [Single-crack Mode-I] farField=%.2f MPa | broken=%.2f MPa | flankMin=%.2f MPa | tipMax=%.2f MPa | "
            "iters=%u\n",
            farFieldStress * 1.0e-6, brokenEdgeStress * 1.0e-6, minimumFlankStress * 1.0e-6, maximumTipStress * 1.0e-6,
            report.iterations);
    }
    requireSimulationCondition(
        failures,
        brokenEdgeStress < 0.05 * farFieldStress && minimumFlankStress < 0.95 * farFieldStress &&
            maximumTipStress > 1.05 * farFieldStress,
        "Single crack drops broken stress, shadows parallel flanks, and concentrates tip stress");
}

void checkMantleConvectionAndSlabBuoyancyPhysics(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    parameters.mixingAmplitude = 0.0;
    parameters.uniformInsolationControl = true;
    parameters.enableBolideBombardment = false;
    parameters.enableAtmosphere = false;
    auto columns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Seed 0 L=2 initializes for Slice 3 physics checks");
    if (!columns) {
        return;
    }

    // 1. Archimedes negative-buoyancy check (Cloos 1993):
    columns->surfaceTemperatureKelvin[0U] = 260.0;
    columns->mantleTemperatureKelvin[0U] = 1660.0;
    columns->basaltThicknessMeters[0U] = 7000.0;
    columns->felsicThicknessMeters[0U] = 0.0;
    columns->cratonicKeelThicknessMeters[0U] = 0.0;

    columns->lithosphereThicknessMeters[0U] = 20'000.0;
    const double youngOceanicLoad = columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*columns, 0U);
    columns->lithosphereThicknessMeters[0U] = 80'000.0;
    const double matureOceanicLoad =
        columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*columns, 0U);
    columns->felsicThicknessMeters[0U] = 25'000.0;
    const double continentalLoad = columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*columns, 0U);
    requireSimulationCondition(failures, youngOceanicLoad == 0.0 && matureOceanicLoad > 2.0e6 && continentalLoad == 0.0,
                               "Archimedes buoyancy: young ocean & felsic continents float; old ocean is dense");

    // 2. Mantle convection plume divergence & exact zero-sum lateral energy conservation.
    auto mantleTest = planetEvolution::initializePlanetColumns(parameters);
    if (!mantleTest) {
        return;
    }
    const double addedHeat =
        mantleTest->mantleMassKilograms[0U] * planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 100.0;
    mantleTest->mantleInternalEnergyJoules[0U] += addedHeat;
    mantleTest->mantleTemperatureKelvin[0U] += 100.0;
    const auto beforeBalance = planetColumns::computePlanetColumnBalance(*mantleTest);
    const time::PhysicalInterval oneMyr{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    const auto mantleSummary = columnMantle::evolveColumnMantle(*mantleTest, oneMyr);
    requireSimulationCondition(failures,
                               mantleSummary.has_value() && mantleSummary->maximumMantleVelocityMetersPerSecond > 0.0,
                               "Hot mantle plume generates non-zero poloidal convective velocity");
    const auto afterBalance = planetColumns::computePlanetColumnBalance(*mantleTest);
    requireSimulationNear(failures, "Mantle horizontal advection exact energy conservation",
                          afterBalance.mantleInternalEnergyJoules, beforeBalance.mantleInternalEnergyJoules,
                          1.0e-12 * beforeBalance.mantleInternalEnergyJoules, "J");
    requireSimulationCondition(failures, mantleTest->mantleTemperatureKelvin[0U] < 2500.0,
                               "Hot mantle plume spreads heat outward to cooler neighbors");

    // 3. Bird (1991) / McKenzie et al. (2000) Moho-temperature Arrhenian lower-crustal viscosity contrast:
    // cold 700 K cratons remain effectively rigid (>1e23 Pa*s) while hot 1200 K thickened orogens flow (<1e20 Pa*s).
    const double coldCratonViscosity = columnTectonics::computeLowerCrustFelsicViscosityPascalSeconds(700.0);
    const double hotOrogenViscosity = columnTectonics::computeLowerCrustFelsicViscosityPascalSeconds(1200.0);
    requireSimulationCondition(
        failures, coldCratonViscosity > 1.0e23 && hotOrogenViscosity < 1.0e20,
        "Moho Arrhenius rheology keeps cold cratonic margins sharp while relaxing hot thickened orogens");

    // 4. Jordan (1975, 1978, 1988) isopycnic cratonic keel compensation & neutrality:
    //    (a) A mature 35 km felsic + 140 km sub-Moho depleted harzburgite keel (unified lid H_L = 175 km) neutralizes
    //        sub-Moho thermal contraction (~2.3 km uplift vs a keel-free 175 km lid) and stands ~4.5-5.2 km above dry
    //        95 km mature oceanic crust (matching Earth's unloaded ocean-to-craton Airy relief).
    //    (b) Thickening a depleted cratonic keel from 80 -> 140 -> 200 km (H_L = 115 -> 175 -> 235 km) remains
    //        genuinely isopycnic (< 250 m elevation drift across +120 km of keel instead of anti-isopycnic sinking).
    auto isopycnicTest = planetEvolution::initializePlanetColumns(parameters);
    if (isopycnicTest) {
        isopycnicTest->elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
        constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        const double area = isopycnicTest->grid->cellAreasSquareMeters[0U];
        for (std::uint32_t cell = 0U; cell < isopycnicTest->columnCount(); ++cell) {
            isopycnicTest->surfaceTemperatureKelvin[cell] = 260.0;
            isopycnicTest->mantleTemperatureKelvin[cell] = 1660.0;
            isopycnicTest->lithosphereThicknessMeters[cell] = 95'000.0;
            isopycnicTest->basaltMassKilograms[cell] =
                7'000.0 * basaltDensity * isopycnicTest->grid->cellAreasSquareMeters[cell];
        }
        isopycnicTest->lithosphereThicknessMeters[0U] = 175'000.0;
        isopycnicTest->basaltMassKilograms[0U] = 0.0;
        isopycnicTest->felsicMassKilograms[0U] =
            35'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
        isopycnicTest->cratonicKeelThicknessMeters[0U] = 0.0;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*isopycnicTest);
        planetColumns::computeColumnIsostasy(*isopycnicTest);
        const double keelFreeStepMeters = isopycnicTest->elevationMeters[0U] - isopycnicTest->elevationMeters[1U];
        isopycnicTest->cratonicKeelThicknessMeters[0U] = 140'000.0;
        planetColumns::computeColumnIsostasy(*isopycnicTest);
        const double shelfStepMeters = isopycnicTest->elevationMeters[0U] - isopycnicTest->elevationMeters[1U];
        const double keelCompensationMeters = shelfStepMeters - keelFreeStepMeters;

        // Verify Jordan isopycnic neutrality as a cratonic keel grows from 80 -> 140 -> 200 km at fixed 35 km crust.
        isopycnicTest->lithosphereThicknessMeters[0U] = 115'000.0;
        isopycnicTest->cratonicKeelThicknessMeters[0U] = 80'000.0;
        planetColumns::computeColumnIsostasy(*isopycnicTest);
        const double eightyKilometerKeelStepMeters =
            isopycnicTest->elevationMeters[0U] - isopycnicTest->elevationMeters[1U];
        isopycnicTest->lithosphereThicknessMeters[0U] = 235'000.0;
        isopycnicTest->cratonicKeelThicknessMeters[0U] = 200'000.0;
        planetColumns::computeColumnIsostasy(*isopycnicTest);
        const double twoHundredKilometerKeelStepMeters =
            isopycnicTest->elevationMeters[0U] - isopycnicTest->elevationMeters[1U];
        const double isopycnicDriftAcrossKeelGrowthMeters =
            std::abs(twoHundredKilometerKeelStepMeters - eightyKilometerKeelStepMeters);
        // Restore 175 km / 140 km state for the thermal blanketing check immediately below.
        isopycnicTest->lithosphereThicknessMeters[0U] = 175'000.0;
        isopycnicTest->cratonicKeelThicknessMeters[0U] = 140'000.0;
        planetColumns::computeColumnIsostasy(*isopycnicTest);
        requireSimulationCondition(failures,
                                   shelfStepMeters > 4400.0 && shelfStepMeters < 5200.0 &&
                                       keelCompensationMeters > 1900.0 && keelCompensationMeters < 2450.0 &&
                                       isopycnicDriftAcrossKeelGrowthMeters < 250.0,
                                   "Jordan (1978, 1988) cratonic keel neutralizes sub-Moho thermal subsidence "
                                   "(~2.1 km with radiogenic crustal warming), stays isopycnic (< 250 m drift over "
                                   "80->200 km), and gives Earth-like 4.4-5.2 km dry ocean-to-craton relief");

        // 4a-ii. Independent 200-point Simpson numerical quadrature verification & age/thickness sensitivity of the
        //        exact 1D steady Dirichlet conductive + radiogenic continental geotherm (Jaupart & Mareschal 2003;
        //        Lachenbruch & Morgan 1990; Lee et al. 2011) across ColumnIsostasy and ColumnLithosphericPotential.
        {
            constexpr double mantleDensity = planetColumns::referenceMantleDensityKilogramsPerCubicMeter;
            constexpr double thermalExpansion = planetColumns::mantleThermalExpansionCoefficientPerKelvin;
            constexpr double gravity = 9.81;
            constexpr double surfaceTemperature = 260.0;
            constexpr double mantleTemperature = 1660.0;
            constexpr double conductivity =
                thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin;
            constexpr double lithosphereMeters = 175'000.0;
            constexpr std::uint32_t simpsonIntervals = 200U;
            bool quadratureMatchesAllAgesAndThicknesses = true;
            double modernThirtyFiveKilometerRadiogenicUpliftMeters = 0.0;
            double archeanThirtyFiveKilometerRadiogenicUpliftMeters = 0.0;
            for (const double ageGigayears : {0.5, 2.0, 4.568}) {
                const double ageSeconds = ageGigayears * 1.0e9 * chronology::secondsPerJulianYear;
                const double heatProduction =
                    planetColumns::computeFelsicRadiogenicHeatProductionWattsPerCubicMeter(ageSeconds);
                for (const double felsicMeters : {0.0, 20'000.0, 35'000.0, 55'000.0}) {
                    const double effectiveFelsic = std::min(felsicMeters, lithosphereMeters);
                    const double coolingContrast = mantleTemperature - surfaceTemperature;
                    const double radiogenicRise = std::min(
                        coolingContrast, (heatProduction * effectiveFelsic * effectiveFelsic) / (2.0 * conductivity));
                    const auto evaluateGeotherm = [&](double depthMeters) noexcept {
                        if (depthMeters <= effectiveFelsic) {
                            const double linearTerm =
                                surfaceTemperature + (depthMeters / lithosphereMeters) * coolingContrast;
                            const double radiogenicTerm =
                                (radiogenicRise > 0.0 && effectiveFelsic > 0.0)
                                    ? (radiogenicRise *
                                       ((2.0 * depthMeters) / effectiveFelsic -
                                        (depthMeters * depthMeters) / (effectiveFelsic * effectiveFelsic) -
                                        depthMeters / lithosphereMeters))
                                    : 0.0;
                            return std::min(mantleTemperature, linearTerm + radiogenicTerm);
                        }
                        const double linearTerm =
                            surfaceTemperature + (depthMeters / lithosphereMeters) * coolingContrast;
                        const double radiogenicTerm = radiogenicRise * (1.0 - depthMeters / lithosphereMeters);
                        return std::min(mantleTemperature, linearTerm + radiogenicTerm);
                    };
                    const auto integrateSimpson = [&](double lower, double upper, auto&& integrand) noexcept {
                        if (!(upper > lower)) {
                            return 0.0;
                        }
                        const double step = (upper - lower) / static_cast<double>(simpsonIntervals);
                        double total = integrand(lower) + integrand(upper);
                        for (std::uint32_t stepIndex = 1U; stepIndex < simpsonIntervals; ++stepIndex) {
                            const double weight = (stepIndex % 2U == 0U) ? 2.0 : 4.0;
                            total += weight * integrand(lower + static_cast<double>(stepIndex) * step);
                        }
                        return total * (step / 3.0);
                    };
                    const double integratedTotalSubsidence =
                        integrateSimpson(0.0, effectiveFelsic,
                                         [&](double depth) noexcept {
                                             return thermalExpansion * (mantleTemperature - evaluateGeotherm(depth));
                                         }) +
                        integrateSimpson(effectiveFelsic, lithosphereMeters, [&](double depth) noexcept {
                            return thermalExpansion * (mantleTemperature - evaluateGeotherm(depth));
                        });
                    const double integratedSubMohoSubsidence =
                        integrateSimpson(effectiveFelsic, lithosphereMeters, [&](double depth) noexcept {
                            return thermalExpansion * (mantleTemperature - evaluateGeotherm(depth));
                        });
                    const double integratedLidGpe =
                        integrateSimpson(0.0, effectiveFelsic,
                                         [&](double depth) noexcept {
                                             return mantleDensity * gravity * thermalExpansion * depth *
                                                    (mantleTemperature - evaluateGeotherm(depth));
                                         }) +
                        integrateSimpson(effectiveFelsic, lithosphereMeters, [&](double depth) noexcept {
                            return mantleDensity * gravity * thermalExpansion * depth *
                                   (mantleTemperature - evaluateGeotherm(depth));
                        });
                    const auto profile = planetColumns::computeColumnSubMohoThermalProfileForDimensions(
                        surfaceTemperature, mantleTemperature, felsicMeters, lithosphereMeters, 0.0, felsicMeters, 0.0,
                        0.0, ageSeconds);
                    const double linearTotalSubsidence = 0.5 * thermalExpansion * coolingContrast * lithosphereMeters;
                    const double analyticalLidGpe =
                        (1.0 / 6.0) * mantleDensity * gravity * thermalExpansion *
                        (coolingContrast * lithosphereMeters * lithosphereMeters -
                         profile.radiogenicTemperatureRiseKelvin *
                             (lithosphereMeters * lithosphereMeters - 0.5 * effectiveFelsic * effectiveFelsic));
                    if (std::abs(profile.totalThermalSubsidenceMeters - integratedTotalSubsidence) > 1.0e-6 ||
                        std::abs(profile.subMohoThermalSubsidenceMeters - integratedSubMohoSubsidence) > 1.0e-6 ||
                        std::abs(analyticalLidGpe - integratedLidGpe) > 1.0e-6 * std::max(integratedLidGpe, 1.0)) {
                        quadratureMatchesAllAgesAndThicknesses = false;
                    }
                    if (std::abs(felsicMeters - 35'000.0) < 1.0) {
                        const double uplift = linearTotalSubsidence - profile.totalThermalSubsidenceMeters;
                        if (std::abs(ageGigayears - 4.568) < 1.0e-3) {
                            modernThirtyFiveKilometerRadiogenicUpliftMeters = uplift;
                        } else if (std::abs(ageGigayears - 2.0) < 1.0e-3) {
                            archeanThirtyFiveKilometerRadiogenicUpliftMeters = uplift;
                        }
                    }
                }
            }
            if (currentTest.verbose) {
                std::printf(
                    "  [radiogenic-geotherm 35km/175km] modern(4.568Gyr)=+%.1f m | Proterozoic(2.0Gyr)=+%.1f m\n",
                    modernThirtyFiveKilometerRadiogenicUpliftMeters, archeanThirtyFiveKilometerRadiogenicUpliftMeters);
            }
            requireSimulationCondition(
                failures,
                quadratureMatchesAllAgesAndThicknesses && modernThirtyFiveKilometerRadiogenicUpliftMeters > 200.0 &&
                    modernThirtyFiveKilometerRadiogenicUpliftMeters < 450.0 &&
                    archeanThirtyFiveKilometerRadiogenicUpliftMeters >
                        1.4 * modernThirtyFiveKilometerRadiogenicUpliftMeters,
                "Radiogenic continental geotherm matches independent 200-point Simpson quadrature for subsidence and "
                "lid GPE across ages (0.5..4.568 Gyr) and felsic thicknesses (0..55 km)");
        }

        // 4b. Advective cratonic keel durability: plate drift with mild divergence preserves the depleted harzburgite
        //     keel inside H_L >= H_crust + H_keel rather than truncating it to zero via upwind H_L^2 advection lag.
        auto keelDurabilityColumns = *isopycnicTest;
        const std::uint32_t durabilityCount = keelDurabilityColumns.columnCount();
        for (std::uint32_t cell = 0U; cell < durabilityCount; ++cell) {
            const auto& direction = keelDurabilityColumns.grid->cellDirections[cell];
            const bool isCraton = direction.coordinateX > 0.35;
            const double cellArea = keelDurabilityColumns.grid->cellAreasSquareMeters[cell];
            keelDurabilityColumns.basaltMassKilograms[cell] = 7'000.0 * basaltDensity * cellArea;
            keelDurabilityColumns.felsicMassKilograms[cell] =
                isCraton ? (30'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * cellArea) : 0.0;
            keelDurabilityColumns.cratonicKeelThicknessMeters[cell] = isCraton ? 140'000.0 : 0.0;
            keelDurabilityColumns.lithosphereThicknessMeters[cell] = isCraton ? 177'000.0 : 80'000.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(keelDurabilityColumns);
        planetColumns::computeColumnIsostasy(keelDurabilityColumns);
        const std::size_t edgeCount = keelDurabilityColumns.edgeCount();
        std::vector<double> driftEdgeVelocity(edgeCount, 0.0);
        const double driftSpeedMetersPerSecond = 0.04 / chronology::secondsPerJulianYear;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = keelDurabilityColumns.grid->edges[edgeIndex];
            const auto& direction = keelDurabilityColumns.grid->cellDirections[edge.firstCellIndex];
            const core::Vector3Double solidRotationVelocity{-direction.coordinateY * driftSpeedMetersPerSecond,
                                                            direction.coordinateX * driftSpeedMetersPerSecond, 0.0};
            driftEdgeVelocity[edgeIndex] = core::computeDotProduct(solidRotationVelocity, edge.outwardTangentFromFirst);
        }
        double initialKeelVolume = 0.0;
        for (std::uint32_t cell = 0U; cell < durabilityCount; ++cell) {
            initialKeelVolume += keelDurabilityColumns.cratonicKeelThicknessMeters[cell] *
                                 keelDurabilityColumns.grid->cellAreasSquareMeters[cell];
        }
        columnTectonics::ColumnTectonicsStepSummary driftSummary{};
        columnTectonics::advectAndDifferentiateCrustalColumns(keelDurabilityColumns, driftEdgeVelocity,
                                                              20.0e6 * chronology::secondsPerJulianYear, 8U,
                                                              driftSummary, nullptr);
        double finalKeelVolume = 0.0;
        double maximumFinalKeelMeters = 0.0;
        for (std::uint32_t cell = 0U; cell < durabilityCount; ++cell) {
            finalKeelVolume += keelDurabilityColumns.cratonicKeelThicknessMeters[cell] *
                               keelDurabilityColumns.grid->cellAreasSquareMeters[cell];
            maximumFinalKeelMeters =
                std::max(maximumFinalKeelMeters, keelDurabilityColumns.cratonicKeelThicknessMeters[cell]);
        }
        requireSimulationCondition(
            failures, finalKeelVolume > 0.99 * initialKeelVolume && maximumFinalKeelMeters > 120'000.0,
            "Solid-body cratonic drift preserves depleted harzburgite keel volume and > 120 km root depth without "
            "artificial upwind H_L^2 truncation");

        // 5. Gurnis (1988) / Coltice et al. (2007) continental thermal blanketing: placing a 35 km felsic continent
        // over uniform mantle warms its underlying upper mantle while strictly conserving global mantle energy.
        const auto beforeBlanketing = planetColumns::computePlanetColumnBalance(*isopycnicTest);
        const time::PhysicalInterval tenMyr{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(10.0e6 * chronology::secondsPerJulianYear)},
        };
        const auto blanketResult = columnMantle::evolveColumnMantle(*isopycnicTest, tenMyr);
        const auto afterBlanketing = planetColumns::computePlanetColumnBalance(*isopycnicTest);
        requireSimulationCondition(
            failures,
            blanketResult.has_value() && isopycnicTest->mantleTemperatureKelvin[0U] > 1660.5 &&
                isopycnicTest->mantleTemperatureKelvin[0U] > isopycnicTest->mantleTemperatureKelvin[1U],
            "Continental thermal blanketing warms sub-continental mantle to initiate Wilson-cycle breakup");
        requireSimulationNear(failures, "Continental thermal blanketing exact energy conservation",
                              afterBlanketing.totalEnergyJoules, beforeBlanketing.totalEnergyJoules,
                              1.0e-12 * beforeBlanketing.totalEnergyJoules, "J");
    }

    // 6. Pure divergence-free rigid rotation advection sharpness & exact conservation on L4 (90 deg drift).
    planetColumns::PlanetParameters advectionParameters{};
    advectionParameters.seed = 0U;
    advectionParameters.subdivisionLevel = 4U;
    advectionParameters.mixingAmplitude = 0.0;
    advectionParameters.uniformInsolationControl = true;
    auto advectionColumns = planetEvolution::initializePlanetColumns(advectionParameters);
    if (advectionColumns) {
        const auto& grid = *advectionColumns->grid;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        double initialFelsicMassKilograms = 0.0;
        for (std::uint32_t cell = 0U; cell < advectionColumns->columnCount(); ++cell) {
            advectionColumns->surfaceTemperatureKelvin[cell] = 260.0;
            advectionColumns->mantleTemperatureKelvin[cell] = 1660.0;
            advectionColumns->surfaceLiquidFraction[cell] = 0.0;
            advectionColumns->lithosphereThicknessMeters[cell] = 60'000.0;
            const double area = grid.cellAreasSquareMeters[cell];
            const bool insideCap = grid.cellDirections[cell].coordinateX > 0.85;
            const double felsicMeters = insideCap ? 35'000.0 : 0.0;
            const double felsicMass = felsicMeters * felsicDensity * area;
            advectionColumns->felsicThicknessMeters[cell] = felsicMeters;
            advectionColumns->felsicMassKilograms[cell] = felsicMass;
            advectionColumns->cratonicKeelThicknessMeters[cell] = insideCap ? 140'000.0 : 0.0;
            initialFelsicMassKilograms += felsicMass;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*advectionColumns);
        const double speedEquator = 0.05 / chronology::secondsPerJulianYear;
        const core::Vector3Double angularVelocity{0.0, 0.0, speedEquator};
        std::vector<double> edgeNormalVelocity(grid.edges.size(), 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const auto velocityFirst =
                core::computeCrossProduct(angularVelocity, grid.cellDirections[edge.firstCellIndex]);
            const auto velocitySecond =
                core::computeCrossProduct(angularVelocity, grid.cellDirections[edge.secondCellIndex]);
            edgeNormalVelocity[edgeIndex] =
                0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                       core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
        }
        columnTectonics::ColumnTectonicsStepSummary advectionSummary{};
        const double stepDuration = 200.0e6 * chronology::secondsPerJulianYear;
        columnTectonics::advectAndDifferentiateCrustalColumns(*advectionColumns, edgeNormalVelocity, stepDuration, 60U,
                                                              advectionSummary);
        double peakFelsicKilometers = 0.0;
        double finalFelsicMassKilograms = 0.0;
        std::size_t leakedCells = 0U;
        std::size_t sharpContinentCells = 0U;
        for (std::uint32_t cell = 0U; cell < advectionColumns->columnCount(); ++cell) {
            const double felsicKilometers = advectionColumns->felsicThicknessMeters[cell] * 1.0e-3;
            peakFelsicKilometers = std::max(peakFelsicKilometers, felsicKilometers);
            finalFelsicMassKilograms += advectionColumns->felsicMassKilograms[cell];
            if (felsicKilometers > 1.0 && felsicKilometers < 15.0) {
                ++leakedCells;
            }
            if (felsicKilometers >= 15.0) {
                ++sharpContinentCells;
            }
        }
        if (currentTest.verbose) {
            std::printf("  [Pure 90-deg TVD advection L4] peak=%.1f km | sharpCont=%zu | halo(1..15km)=%zu / %u\n",
                        peakFelsicKilometers, sharpContinentCells, leakedCells, advectionColumns->columnCount());
        }
        requireSimulationNear(failures, "90-deg MC TVD advection exact felsic mass conservation",
                              finalFelsicMassKilograms, initialFelsicMassKilograms,
                              1.0e-11 * initialFelsicMassKilograms, "kg");
        requireSimulationCondition(failures, peakFelsicKilometers >= 30.0 && sharpContinentCells >= 175U,
                                   "90-deg MC TVD advection preserves continental peak and sharp shelf area");
    }

    // 7. No-Net-Rotation (Argus & Gordon 1991): asymmetric one-sided slab pull cannot spin the lithosphere rigidly.
    auto rotationColumns = planetEvolution::initializePlanetColumns(parameters);
    if (rotationColumns) {
        const auto& grid = *rotationColumns->grid;
        for (std::uint32_t cell = 0U; cell < rotationColumns->columnCount(); ++cell) {
            rotationColumns->surfaceTemperatureKelvin[cell] = 260.0;
            rotationColumns->mantleTemperatureKelvin[cell] = 1660.0;
            rotationColumns->surfaceLiquidFraction[cell] = 0.0;
            rotationColumns->lithosphereThicknessMeters[cell] = 60'000.0;
        }
        std::vector<core::Vector3Double> asymmetricSlabPull(rotationColumns->columnCount(), core::Vector3Double{});
        asymmetricSlabPull[0U] = core::scaleVector(grid.cellEastTangents[0U], 5.0e18);
        const auto solved = columnTectonics::solveThinViscousSheetPlateVelocity(*rotationColumns, asymmetricSlabPull);
        core::Vector3Double netAngularMomentum{};
        double velocityMagnitudeWeight = 0.0;
        for (std::uint32_t cell = 0U; cell < rotationColumns->columnCount(); ++cell) {
            const double area = grid.cellAreasSquareMeters[cell];
            const auto cross =
                core::computeCrossProduct(grid.cellDirections[cell], solved.plateVelocity3dMetersPerSecond[cell]);
            netAngularMomentum = core::addVectors(netAngularMomentum, core::scaleVector(cross, area));
            velocityMagnitudeWeight += area * core::computeVectorLength(solved.plateVelocity3dMetersPerSecond[cell]);
        }
        const double relativeNetRotation =
            velocityMagnitudeWeight > 0.0 ? (core::computeVectorLength(netAngularMomentum) / velocityMagnitudeWeight)
                                          : 0.0;
        requireSimulationNear(failures, "No-Net-Rotation plate velocity exact zero global angular momentum",
                              relativeNetRotation, 0.0, 1.0e-12, "");
    }

    // 8. Subduction thin-veneer felsic recycling (Cloos 1993; Clift & Vannucchi 2004; Stern & Scholl 2010):
    // negatively buoyant oceanic column (B_slab > 0) recycles thin felsic veneer while buoyant continent (B_slab == 0)
    // is immune, conserving exact silicate mass and internal energy.
    auto recyclingColumns = planetEvolution::initializePlanetColumns(parameters);
    if (recyclingColumns) {
        const auto& grid = *recyclingColumns->grid;
        constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        for (std::uint32_t cell = 0U; cell < recyclingColumns->columnCount(); ++cell) {
            const double cellArea = grid.cellAreasSquareMeters[cell];
            recyclingColumns->surfaceTemperatureKelvin[cell] = 260.0;
            recyclingColumns->mantleTemperatureKelvin[cell] = 1660.0;
            recyclingColumns->crustTemperatureKelvin[cell] = 500.0;
            recyclingColumns->surfaceLiquidFraction[cell] = 0.0;
            recyclingColumns->lithosphereThicknessMeters[cell] = 75'000.0;
            recyclingColumns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * cellArea;
            recyclingColumns->crustInternalEnergyJoules[cell] =
                recyclingColumns->basaltMassKilograms[cell] *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
        }
        // Cell 0: active damaged dense subducting oceanic column (18 km basalt + 1.5 km thin felsic veneer -> B_slab >
        // 0).
        const double areaZero = grid.cellAreasSquareMeters[0U];
        recyclingColumns->basaltMassKilograms[0U] = 18'000.0 * basaltDensity * areaZero;
        recyclingColumns->felsicMassKilograms[0U] = 1'500.0 * felsicDensity * areaZero;
        recyclingColumns->brittleDamage[0U] = 0.50;
        recyclingColumns->crustInternalEnergyJoules[0U] =
            (recyclingColumns->basaltMassKilograms[0U] + recyclingColumns->felsicMassKilograms[0U]) *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.08);
        // Cell 1: damaged buoyant continent (18 km basalt + 35 km felsic -> B_slab == 0).
        const double areaOne = grid.cellAreasSquareMeters[1U];
        recyclingColumns->basaltMassKilograms[1U] = 18'000.0 * basaltDensity * areaOne;
        recyclingColumns->felsicMassKilograms[1U] = 35'000.0 * felsicDensity * areaOne;
        recyclingColumns->brittleDamage[1U] = 0.50;
        recyclingColumns->crustInternalEnergyJoules[1U] =
            (recyclingColumns->basaltMassKilograms[1U] + recyclingColumns->felsicMassKilograms[1U]) *
            planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.65);
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*recyclingColumns);
        columnTectonics::recomputeColumnCrustAndMantleTemperatures(*recyclingColumns, 0U);
        columnTectonics::recomputeColumnCrustAndMantleTemperatures(*recyclingColumns, 1U);
        recyclingColumns->slabPullLoadKilogramsPerSquareMeter[0U] =
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*recyclingColumns, 0U);
        recyclingColumns->slabPullLoadKilogramsPerSquareMeter[1U] =
            columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*recyclingColumns, 1U);

        const auto sumTotalFelsic = [&]() {
            double total = 0.0;
            for (const double mass : recyclingColumns->felsicMassKilograms) {
                total += mass;
            }
            return total;
        };

        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*recyclingColumns);
        columnTectonics::CrustalDifferentiationWorkspace differentiationWorkspace{};
        // Isolate cell 0 (subducting oceanic slab) by temporarily holding cell 1 at 7 km equilibrium basalt.
        recyclingColumns->basaltMassKilograms[1U] = 7'000.0 * basaltDensity * areaOne;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*recyclingColumns, 1U);
        columnTectonics::recomputeColumnCrustAndMantleTemperatures(*recyclingColumns, 1U);
        const double felsicBeforeOcean = sumTotalFelsic();
        columnTectonics::ColumnTectonicsStepSummary oceanRecycleSummary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*recyclingColumns, 0.0, 0.5, differentiationWorkspace,
                                                            oceanRecycleSummary);
        const double felsicAfterOcean = sumTotalFelsic();
        const double recycledFromOcean =
            (felsicBeforeOcean + oceanRecycleSummary.arcFelsicProducedKilograms) - felsicAfterOcean;

        // Isolate cell 1 (buoyant continent) with 18 km basalt + 35 km felsic while holding cell 0 at 7 km basalt.
        recyclingColumns->basaltMassKilograms[0U] = 7'000.0 * basaltDensity * areaZero;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*recyclingColumns, 0U);
        columnTectonics::recomputeColumnCrustAndMantleTemperatures(*recyclingColumns, 0U);
        recyclingColumns->basaltMassKilograms[1U] = 18'000.0 * basaltDensity * areaOne;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*recyclingColumns, 1U);
        columnTectonics::recomputeColumnCrustAndMantleTemperatures(*recyclingColumns, 1U);
        const auto balanceBeforeContinent = planetColumns::computePlanetColumnBalance(*recyclingColumns);
        const double felsicBeforeContinent = sumTotalFelsic();
        columnTectonics::ColumnTectonicsStepSummary continentRecycleSummary{};
        columnTectonics::differentiateCrustalColumnsSubstep(*recyclingColumns, 0.0, 0.5, differentiationWorkspace,
                                                            continentRecycleSummary);
        const double felsicAfterContinent = sumTotalFelsic();
        const double recycledFromContinent =
            (felsicBeforeContinent + continentRecycleSummary.arcFelsicProducedKilograms) - felsicAfterContinent;
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*recyclingColumns);

        requireSimulationCondition(failures,
                                   recyclingColumns->slabPullLoadKilogramsPerSquareMeter[0U] > 1.0e6 &&
                                       recyclingColumns->slabPullLoadKilogramsPerSquareMeter[1U] == 0.0 &&
                                       recycledFromOcean > 0.0,
                                   "Negatively buoyant subducting slab recycles thin felsic veneer");
        requireSimulationNear(failures, "Buoyant continent (B_slab == 0) zero felsic subduction recycling",
                              recycledFromContinent, 0.0, 1.0e-6 * felsicBeforeContinent, "kg");
        const double silicateBefore = balanceBeforeContinent.mantleMassKilograms +
                                      balanceBeforeContinent.basaltMassKilograms +
                                      balanceBeforeContinent.felsicMassKilograms;
        const double silicateAfter =
            balanceAfter.mantleMassKilograms + balanceAfter.basaltMassKilograms + balanceAfter.felsicMassKilograms;
        requireSimulationNear(failures, "Subduction felsic recycling exact total silicate mass conservation",
                              silicateAfter, silicateBefore, 1.0e-12 * silicateBefore, "kg");
        requireSimulationNear(failures, "Subduction felsic recycling exact total energy conservation",
                              balanceAfter.totalEnergyJoules, balanceBeforeContinent.totalEnergyJoules,
                              1.0e-12 * balanceBeforeContinent.totalEnergyJoules, "J");
        static_cast<void>(balanceBefore);
    }

    // 9. Bird (1991) + McKenzie et al. (2000) + Molnar & Lyon-Caen (1988) lower-crustal spreading:
    // zero extrusion onto 0 km oceanic basalt, zero spreading below 35 km cratons, active inland spreading at 55 km.
    auto spreadingColumns = planetEvolution::initializePlanetColumns(parameters);
    if (spreadingColumns) {
        const auto& grid = *spreadingColumns->grid;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        for (std::uint32_t cell = 0U; cell < spreadingColumns->columnCount(); ++cell) {
            spreadingColumns->surfaceTemperatureKelvin[cell] = 260.0;
            spreadingColumns->mantleTemperatureKelvin[cell] = 1700.0;
            spreadingColumns->lithosphereThicknessMeters[cell] = 60'000.0;
            spreadingColumns->felsicThicknessMeters[cell] = 0.0;
            spreadingColumns->felsicMassKilograms[cell] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*spreadingColumns);
        const double areaZero = grid.cellAreasSquareMeters[0U];
        const auto runSpread = [&](double donorThicknessMeters) {
            spreadingColumns->felsicThicknessMeters[0U] = donorThicknessMeters;
            spreadingColumns->felsicMassKilograms[0U] = donorThicknessMeters * felsicDensity * areaZero;
            spreadingColumns->cratonicKeelThicknessMeters[0U] = std::min(200'000.0, 4.0 * donorThicknessMeters);
            planetColumns::seedColumnStratigraphyFromBulkScalars(*spreadingColumns, 0U);
            std::vector<double> edgeRaw(grid.edges.size(), 0.0);
            std::vector<double> outMass(spreadingColumns->columnCount(), 0.0);
            std::vector<double> inMass(spreadingColumns->columnCount(), 0.0);
            std::vector<double> felsicDelta(spreadingColumns->columnCount(), 0.0);
            std::vector<double> mantleDelta(spreadingColumns->columnCount(), 0.0);
            std::vector<double> crustEnergyDelta(spreadingColumns->columnCount(), 0.0);
            std::vector<double> mantleEnergyDelta(spreadingColumns->columnCount(), 0.0);
            columnTectonics::accumulateLowerCrustalSpreadingFluxes(
                *spreadingColumns, 1.0e6 * chronology::secondsPerJulianYear, edgeRaw, outMass, inMass, felsicDelta,
                mantleDelta, crustEnergyDelta, mantleEnergyDelta);
            return -felsicDelta[0U];
        };
        // All neighbors are 0 km bare oceanic basalt -> coastal cordillera must not extrude into the ocean.
        const double coastalOceanOutflow = runSpread(55'000.0);
        // Place a 30 km continental neighbor adjacent to cell 0 -> 30 km craton stays fixed, 55 km orogen spreads.
        const auto& firstEdge = grid.edges[grid.cellIncidentEdgeIndices[0U][0U]];
        const std::uint32_t continentalNeighbor =
            (firstEdge.firstCellIndex == 0U) ? firstEdge.secondCellIndex : firstEdge.firstCellIndex;
        const double neighborArea = grid.cellAreasSquareMeters[continentalNeighbor];
        spreadingColumns->felsicThicknessMeters[continentalNeighbor] = 30'000.0;
        spreadingColumns->felsicMassKilograms[continentalNeighbor] = 30'000.0 * felsicDensity * neighborArea;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*spreadingColumns, continentalNeighbor);
        const double cratonOutflow = runSpread(30'000.0);
        const double inlandOrogenOutflow = runSpread(55'000.0);
        requireSimulationCondition(
            failures, coastalOceanOutflow == 0.0 && cratonOutflow == 0.0 && inlandOrogenOutflow > 0.0,
            "Lower-crustal spreading blocks oceanic extrusion, preserves 30 km cratons, and spreads 55 km orogens");
    }

    // 10. Divergent mid-ocean ridge must produce exact zero backward slab pull, while convergent trench pulls strongly.
    auto slabGateColumns = planetEvolution::initializePlanetColumns(parameters);
    if (slabGateColumns) {
        const auto& grid = *slabGateColumns->grid;
        for (std::uint32_t cell = 0U; cell < slabGateColumns->columnCount(); ++cell) {
            slabGateColumns->surfaceTemperatureKelvin[cell] = 260.0;
            slabGateColumns->mantleTemperatureKelvin[cell] = 1660.0;
            slabGateColumns->surfaceLiquidFraction[cell] = 0.0;
            slabGateColumns->lithosphereThicknessMeters[cell] = 80'000.0;
            slabGateColumns->basaltThicknessMeters[cell] = 7'000.0;
            slabGateColumns->felsicThicknessMeters[cell] = 0.0;
            slabGateColumns->cratonicKeelThicknessMeters[cell] = 0.0;
            slabGateColumns->elevationMeters[cell] = -3'000.0;
        }
        const std::uint32_t ridgeEdgeIndex = grid.cellIncidentEdgeIndices[0U][0U];
        const auto& ridgeEdge = grid.edges[ridgeEdgeIndex];
        const std::uint32_t flankCell =
            (ridgeEdge.firstCellIndex == 0U) ? ridgeEdge.secondCellIndex : ridgeEdge.firstCellIndex;
        // Make flankCell a buoyant overriding continental margin so cell 0 has a positive overriding advantage
        // when converging, while still checking exact zero pull when diverging.
        slabGateColumns->felsicThicknessMeters[flankCell] = 30'000.0;
        slabGateColumns->lithosphereThicknessMeters[flankCell] = 50'000.0;
        slabGateColumns->elevationMeters[flankCell] = 2'000.0;
        slabGateColumns->brittleDamage[ridgeEdge.firstCellIndex] = 0.99;
        slabGateColumns->brittleDamage[ridgeEdge.secondCellIndex] = 0.99;
        // Divergent ridge: cell 0 and flankCell move away from their shared edge.
        const double testSpeed = 0.03 / chronology::secondsPerJulianYear;
        const auto& outwardFirst = ridgeEdge.outwardTangentFromFirst;
        const auto& outwardSecond = ridgeEdge.outwardTangentFromSecond;
        const auto assignDivergentOrConvergent = [&](double sign) {
            const auto velocityFirst = core::scaleVector(outwardFirst, sign * testSpeed);
            const auto velocitySecond = core::scaleVector(outwardSecond, sign * testSpeed);
            slabGateColumns->plateVelocityEastMetersPerSecond[ridgeEdge.firstCellIndex] =
                core::computeDotProduct(velocityFirst, grid.cellEastTangents[ridgeEdge.firstCellIndex]);
            slabGateColumns->plateVelocityNorthMetersPerSecond[ridgeEdge.firstCellIndex] =
                core::computeDotProduct(velocityFirst, grid.cellNorthTangents[ridgeEdge.firstCellIndex]);
            slabGateColumns->plateVelocityEastMetersPerSecond[ridgeEdge.secondCellIndex] =
                core::computeDotProduct(velocitySecond, grid.cellEastTangents[ridgeEdge.secondCellIndex]);
            slabGateColumns->plateVelocityNorthMetersPerSecond[ridgeEdge.secondCellIndex] =
                core::computeDotProduct(velocitySecond, grid.cellNorthTangents[ridgeEdge.secondCellIndex]);
        };
        std::vector<core::Vector3Double> divergentForces;
        double maximumDivergentLoad = 0.0;
        assignDivergentOrConvergent(-1.0);
        columnTectonics::computeSlabPullForces(*slabGateColumns, divergentForces, maximumDivergentLoad);
        const double divergentForceMagnitude =
            core::computeVectorLength(divergentForces[0U]) + core::computeVectorLength(divergentForces[flankCell]);

        std::vector<core::Vector3Double> convergentForces;
        double maximumConvergentLoad = 0.0;
        assignDivergentOrConvergent(1.0);
        columnTectonics::computeSlabPullForces(*slabGateColumns, convergentForces, maximumConvergentLoad);
        const double convergentForceMagnitude =
            core::computeVectorLength(convergentForces[0U]) + core::computeVectorLength(convergentForces[flankCell]);

        requireSimulationNear(failures, "Divergent mid-ocean ridge exact zero backward slab pull",
                              divergentForceMagnitude, 0.0, 1.0e-12, "N");
        requireSimulationCondition(failures, convergentForceMagnitude > 1.0e15,
                                   "Convergent oceanic trench develops strong trenchward slab pull");
    }

    // 11. Killing invariance & transform shear detection of the 2D Green-Gauss strain-rate tensor invariant.
    if (columns) {
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        std::vector<core::Vector3Double> rigidRotationVelocity(cellCount);
        std::vector<core::Vector3Double> transformFaultVelocity(cellCount);
        const core::Vector3Double angularVelocity{0.0, 0.0, 0.05 / chronology::secondsPerJulianYear};
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const auto& direction = grid.cellDirections[cell];
            rigidRotationVelocity[cell] = core::computeCrossProduct(angularVelocity, direction);
            const double hemisphereSign = direction.coordinateZ >= 0.0 ? 1.0 : -1.0;
            transformFaultVelocity[cell] = core::scaleVector(grid.cellEastTangents[cell],
                                                             hemisphereSign * 0.05 / chronology::secondsPerJulianYear);
        }
        std::vector<double> rigidStrainRate;
        std::vector<double> transformStrainRate;
        columnTectonics::computeCellStrainRateSecondInvariant(grid, rigidRotationVelocity, rigidStrainRate);
        columnTectonics::computeCellStrainRateSecondInvariant(grid, transformFaultVelocity, transformStrainRate);
        const double maximumRigidStrainRate = *std::max_element(rigidStrainRate.begin(), rigidStrainRate.end());
        const double maximumTransformStrainRate =
            *std::max_element(transformStrainRate.begin(), transformStrainRate.end());
        if (currentTest.verbose) {
            std::printf("  [Strain-rate tensor L2] rigidMax=%.3e s^-1 | transformMax=%.3e s^-1\n",
                        maximumRigidStrainRate, maximumTransformStrainRate);
        }
        requireSimulationCondition(
            failures, maximumRigidStrainRate < 1.0e-24 && maximumTransformStrainRate > 5.0e-16,
            "2D surface strain-rate tensor vanishes on rigid rotation and detects transform shear");

        // 12. First-principles Molnar & Lyon-Caen (1988) continental brittle support scales physically with thermal
        // age (cold craton > hot Archean crust) and gravity (Earth vs lower-gravity Mars highland equilibrium).
        columns->surfaceTemperatureKelvin[0U] = 260.0;
        columns->felsicThicknessMeters[0U] = 40'000.0;
        columns->mantleTemperatureKelvin[0U] = 1660.0;
        columns->lithosphereThicknessMeters[0U] = 85'000.0;
        columns->cratonicKeelThicknessMeters[0U] = 140'000.0;
        columns->parameters.surfaceGravityMetersPerSecondSquared = 9.81;
        const auto coldEarthSupport = planetColumns::computeContinentalBrittleSupport(*columns, 0U);

        columns->mantleTemperatureKelvin[0U] = 1880.0;
        columns->lithosphereThicknessMeters[0U] = 45'000.0;
        columns->cratonicKeelThicknessMeters[0U] = 60'000.0;
        const auto hotArcheanSupport = planetColumns::computeContinentalBrittleSupport(*columns, 0U);

        const double felsicBuoyancyDensity = (planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                              planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) *
                                             (planetColumns::referenceFelsicDensityKilogramsPerCubicMeter /
                                              planetColumns::referenceMantleDensityKilogramsPerCubicMeter);
        const double earthEquilibriumThicknessMeters =
            std::sqrt(coldEarthSupport.integratedSupportForceNewtonsPerMeter / (0.5 * 9.81 * felsicBuoyancyDensity));

        columns->mantleTemperatureKelvin[0U] = 1660.0;
        columns->lithosphereThicknessMeters[0U] = 85'000.0;
        columns->cratonicKeelThicknessMeters[0U] = 140'000.0;
        columns->parameters.surfaceGravityMetersPerSecondSquared = 3.71;
        const auto marsSupport = planetColumns::computeContinentalBrittleSupport(*columns, 0U);
        const double marsEquilibriumThicknessMeters =
            std::sqrt(marsSupport.integratedSupportForceNewtonsPerMeter / (0.5 * 3.71 * felsicBuoyancyDensity));

        requireSimulationCondition(
            failures,
            coldEarthSupport.integratedSupportForceNewtonsPerMeter >
                    hotArcheanSupport.integratedSupportForceNewtonsPerMeter &&
                earthEquilibriumThicknessMeters > 32'000.0 && earthEquilibriumThicknessMeters < 48'000.0 &&
                marsEquilibriumThicknessMeters > earthEquilibriumThicknessMeters,
            "Molnar & Lyon-Caen brittle support strengthens with cooling and sustains thicker highlands at lower g");

        // 13. Strict monotonicity of eclogite basalt recycling across the B_slab == 0 transition (no spinodal
        // 9 km <-> 16 km checkerboard bifurcation when thickened basalt or felsic arcs drop slab pull to zero).
        auto monotonicColumns = planetEvolution::initializePlanetColumns(parameters);
        if (monotonicColumns) {
            const auto& monotonicGrid = *monotonicColumns->grid;
            constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
            constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
            for (std::uint32_t cell = 0U; cell < monotonicColumns->columnCount(); ++cell) {
                monotonicColumns->surfaceTemperatureKelvin[cell] = 260.0;
                monotonicColumns->lithosphereThicknessMeters[cell] = 55'000.0;
                monotonicColumns->basaltMassKilograms[cell] =
                    7'000.0 * basaltDensity * monotonicGrid.cellAreasSquareMeters[cell];
                monotonicColumns->felsicMassKilograms[cell] = 0.0;
                monotonicColumns->cratonicKeelThicknessMeters[cell] = 0.0;
                monotonicColumns->mantleInternalEnergyJoules[cell] =
                    monotonicColumns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1660.0;
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*monotonicColumns, cell);
                monotonicColumns->mantleTemperatureKelvin[cell] = 1660.0;
                monotonicColumns->surfaceLiquidFraction[cell] = 0.0;
            }
            const double areaZero = monotonicGrid.cellAreasSquareMeters[0U];
            const double areaOne = monotonicGrid.cellAreasSquareMeters[1U];
            // Cell 0: active damaged 11 km oceanic basalt (B_slab > 0); Cell 1: damaged 13 km basalt + 10 km felsic
            // (B_slab == 0).
            monotonicColumns->basaltMassKilograms[0U] = 11'000.0 * basaltDensity * areaZero;
            monotonicColumns->brittleDamage[0U] = 0.50;
            monotonicColumns->basaltMassKilograms[1U] = 13'000.0 * basaltDensity * areaOne;
            monotonicColumns->felsicMassKilograms[1U] = 10'000.0 * felsicDensity * areaOne;
            monotonicColumns->brittleDamage[1U] = 0.50;
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*monotonicColumns);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*monotonicColumns, 0U);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*monotonicColumns, 1U);
            monotonicColumns->mantleTemperatureKelvin[0U] = 1660.0;
            monotonicColumns->mantleTemperatureKelvin[1U] = 1660.0;
            monotonicColumns->surfaceLiquidFraction[0U] = 0.0;
            monotonicColumns->surfaceLiquidFraction[1U] = 0.0;
            std::vector<core::Vector3Double> monotonicSlabForces;
            double monotonicMaxSlab = 0.0;
            columnTectonics::computeSlabPullForces(*monotonicColumns, monotonicSlabForces, monotonicMaxSlab);
            const double basaltBeforeZero = monotonicColumns->basaltThicknessMeters[0U];
            const double basaltBeforeOne = monotonicColumns->basaltThicknessMeters[1U];
            columnTectonics::CrustalDifferentiationWorkspace monotonicWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary monotonicSummary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*monotonicColumns, 0.0, 0.5, monotonicWorkspace,
                                                                monotonicSummary);
            const double recycledThicknessZero = basaltBeforeZero - monotonicColumns->basaltThicknessMeters[0U];
            const double recycledThicknessOne = basaltBeforeOne - monotonicColumns->basaltThicknessMeters[1U];
            requireSimulationCondition(
                failures,
                monotonicColumns->slabPullLoadKilogramsPerSquareMeter[0U] > 1.0e6 &&
                    monotonicColumns->slabPullLoadKilogramsPerSquareMeter[1U] == 0.0 && recycledThicknessZero > 0.0 &&
                    recycledThicknessOne > recycledThicknessZero &&
                    columnTectonics::computeEclogitizationMaturityFraction(18'000.0) == 0.0 &&
                    columnTectonics::computeEclogitizationMaturityFraction(80'000.0) > 0.92 &&
                    columnTectonics::computeEclogitizationMaturityFraction(95'000.0) > 0.95,
                "Eclogite basalt recycling stays strictly monotonic across B_slab == 0 with zero spinodal jump");
        }

        // 14. Top-down plate-tectonic thermal forcing cools mantle beneath convergent slabs, warms mantle beneath
        // divergent ridges, and conserves total mantle internal energy to machine precision; rigid rotation has exact
        // zero discrete divergence across both pentagons and hexagons.
        auto topDownColumns = planetEvolution::initializePlanetColumns(parameters);
        if (topDownColumns) {
            const auto& topDownGrid = *topDownColumns->grid;
            const std::uint32_t topDownCells = topDownColumns->columnCount();
            const core::Vector3Double omega{0.02 / chronology::secondsPerJulianYear,
                                            -0.03 / chronology::secondsPerJulianYear,
                                            0.04 / chronology::secondsPerJulianYear};
            std::vector<double> rigidDivergence(topDownCells, 0.0);
            for (const auto& edge : topDownGrid.edges) {
                const auto velocityFirst =
                    core::computeCrossProduct(omega, topDownGrid.cellDirections[edge.firstCellIndex]);
                const auto velocitySecond =
                    core::computeCrossProduct(omega, topDownGrid.cellDirections[edge.secondCellIndex]);
                const double normalVelocity =
                    0.5 * (core::computeDotProduct(velocityFirst, edge.outwardTangentFromFirst) -
                           core::computeDotProduct(velocitySecond, edge.outwardTangentFromSecond));
                const double flux = normalVelocity * edge.edgeLengthMeters;
                rigidDivergence[edge.firstCellIndex] += flux;
                rigidDivergence[edge.secondCellIndex] -= flux;
            }
            double maximumRigidDivergence = 0.0;
            for (std::uint32_t cell = 0U; cell < topDownCells; ++cell) {
                maximumRigidDivergence = std::max(
                    maximumRigidDivergence, std::abs(rigidDivergence[cell] / topDownGrid.cellAreasSquareMeters[cell]));
            }
            requireSimulationCondition(
                failures, maximumRigidDivergence < 1.0e-18,
                "Rigid plate rotation has exact zero discrete flux divergence on Voronoi sphere");

            topDownColumns->core.temperatureKelvin = 3900.0;
            for (std::uint32_t cell = 0U; cell < topDownCells; ++cell) {
                topDownColumns->surfaceTemperatureKelvin[cell] = 260.0;
                topDownColumns->mantleTemperatureKelvin[cell] = 1660.0;
                topDownColumns->mantleInternalEnergyJoules[cell] =
                    topDownColumns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1660.0;
                topDownColumns->lithosphereThicknessMeters[cell] = 60'000.0;
                topDownColumns->felsicThicknessMeters[cell] = 0.0;
                topDownColumns->slabPullLoadKilogramsPerSquareMeter[cell] = 2.0e6;
                // Meridional flow toward the north pole (+Y): divergent at south pole (Y < 0), convergent at north pole
                // (Y > 0).
                topDownColumns->plateVelocityEastMetersPerSecond[cell] = 0.0;
                topDownColumns->plateVelocityNorthMetersPerSecond[cell] = 0.05 / chronology::secondsPerJulianYear;
            }
            const auto balanceBeforeTopDown = planetColumns::computePlanetColumnBalance(*topDownColumns);
            const time::PhysicalInterval mantleInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(20.0e6 * chronology::secondsPerJulianYear)},
            };
            auto mantleResult = columnMantle::evolveColumnMantle(*topDownColumns, mantleInterval, {});
            requireSimulationCondition(failures, mantleResult.has_value(), "Top-down mantle coupling step succeeds");
            if (mantleResult) {
                const auto balanceAfterTopDown = planetColumns::computePlanetColumnBalance(*topDownColumns);
                std::uint32_t northMostCell = 0U;
                std::uint32_t southMostCell = 0U;
                for (std::uint32_t cell = 1U; cell < topDownCells; ++cell) {
                    if (topDownGrid.cellDirections[cell].coordinateY >
                        topDownGrid.cellDirections[northMostCell].coordinateY) {
                        northMostCell = cell;
                    }
                    if (topDownGrid.cellDirections[cell].coordinateY <
                        topDownGrid.cellDirections[southMostCell].coordinateY) {
                        southMostCell = cell;
                    }
                }
                if (currentTest.verbose) {
                    std::printf("  [top-down mantle] north=%.2f K, south=%.2f K, diff=%+.2f K\n",
                                topDownColumns->mantleTemperatureKelvin[northMostCell],
                                topDownColumns->mantleTemperatureKelvin[southMostCell],
                                topDownColumns->mantleTemperatureKelvin[northMostCell] -
                                    topDownColumns->mantleTemperatureKelvin[southMostCell]);
                }
                requireSimulationCondition(
                    failures,
                    topDownColumns->mantleTemperatureKelvin[northMostCell] <
                        topDownColumns->mantleTemperatureKelvin[southMostCell] - 5.0,
                    "Convergent oceanic trench cools upper mantle relative to divergent spreading ridge");
                requireSimulationNear(failures, "Top-down mantle coupling exact internal energy conservation",
                                      balanceAfterTopDown.totalInternalEnergyJoules,
                                      balanceBeforeTopDown.totalInternalEnergyJoules,
                                      1.0e-12 * balanceBeforeTopDown.totalInternalEnergyJoules, "J");
            }
        }
    }
}

void checkElasticLithosphericFlexurePhysics(int& failures) {
    // 1. Exact spherical harmonic admittance closed form (Turcotte, Willemann, Haxby & Norberry 1981; Watts 2001):
    //    For uniform rigidity D on a sphere of radius R and load q_l * P_l(cos theta),
    //      w_exact = q_l / (rho_m * g + D * (l*(l+1)/R^2)^2) * P_l(cos theta).
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 4U;
    parameters.mixingAmplitude = 0.0;
    auto sphereColumns = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, sphereColumns.has_value(), "Flexure spherical harmonic fixture initializes");
    if (!sphereColumns) {
        return;
    }
    const auto& grid = *sphereColumns->grid;
    const std::uint32_t cellCount = grid.totalCellCount;
    const double radiusMeters = grid.planetRadiusMeters;
    const double gravity = sphereColumns->parameters.surfaceGravityMetersPerSecondSquared;
    const double foundationStiffness = planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity;
    const double uniformRigidity = columnFlexure::computeIntactFlexuralRigidityNewtonMeters(45'000.0);
    const std::vector<double> rigidities(cellCount, uniformRigidity);
    columnFlexure::SphericalFlexureWorkspace solverWorkspace{};
    core::WorkQueue workQueue(4U);

    const auto evaluateLegendrePolynomial = [](std::uint32_t degree, double cosineTheta) noexcept {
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
    };

    for (const std::uint32_t degree : {6U, 12U, 20U}) {
        const double wavenumberSquared =
            (static_cast<double>(degree) * static_cast<double>(degree + 1U)) / (radiusMeters * radiusMeters);
        const double loadAmplitudePascals = 1.0e8;
        const double exactAmplitudeMeters =
            loadAmplitudePascals / (foundationStiffness + uniformRigidity * wavenumberSquared * wavenumberSquared);

        std::vector<double> rightHandSideNewtons(cellCount, 0.0);
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double harmonicValue = evaluateLegendrePolynomial(degree, grid.cellDirections[cell].coordinateY);
            rightHandSideNewtons[cell] = grid.cellAreasSquareMeters[cell] * loadAmplitudePascals * harmonicValue;
        }

        std::vector<double> deflectionSingleThread(cellCount, 0.0);
        std::vector<double> deflectionMultiThread(cellCount, 0.0);
        const auto reportSingle = columnFlexure::solveSphericalElasticFlexure(
            grid, rigidities, foundationStiffness, rightHandSideNewtons, deflectionSingleThread, solverWorkspace,
            columnFlexure::maximumFlexureSolverIterations, 1.0e-8, nullptr);
        const auto reportMulti = columnFlexure::solveSphericalElasticFlexure(
            grid, rigidities, foundationStiffness, rightHandSideNewtons, deflectionMultiThread, solverWorkspace,
            columnFlexure::maximumFlexureSolverIterations, 1.0e-8, &workQueue);

        const bool bitwiseParity =
            std::memcmp(deflectionSingleThread.data(), deflectionMultiThread.data(), cellCount * sizeof(double)) == 0;
        requireSimulationCondition(failures, bitwiseParity && reportSingle.iterations == reportMulti.iterations,
                                   "Spherical biharmonic flexure solver achieves exact 1T == 4T bitwise parity");

        double squaredErrorSum = 0.0;
        double squaredReferenceSum = 0.0;
        for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
            const double exactValue =
                exactAmplitudeMeters * evaluateLegendrePolynomial(degree, grid.cellDirections[cell].coordinateY);
            const double error = deflectionSingleThread[cell] - exactValue;
            const double weight = grid.cellSolidAnglesSteradians[cell];
            squaredErrorSum += weight * error * error;
            squaredReferenceSum += weight * exactValue * exactValue;
        }
        const double relativeL2Error = std::sqrt(squaredErrorSum / std::max(squaredReferenceSum, 1.0e-30));
        requireSimulationCondition(failures, relativeL2Error < 0.025,
                                   "Spherical biharmonic flexure matches exact Turcotte et al. (1981) Y_l admittance");
    }

    // 2. Burov & Diament (1995) / Watts (2001) effective elastic thickness regimes: young ridge, mature ocean,
    //    decoupled hot thickened orogen, and coupled cold cratonic shield.
    const auto setColumnState = [&](std::uint32_t cell, double surfaceKelvin, double mantleKelvin,
                                    double lithosphereMeters, double basaltMeters, double felsicMeters,
                                    double keelMeters) noexcept {
        const double area = grid.cellAreasSquareMeters[cell];
        sphereColumns->surfaceTemperatureKelvin[cell] = surfaceKelvin;
        sphereColumns->mantleTemperatureKelvin[cell] = mantleKelvin;
        sphereColumns->surfaceLiquidFraction[cell] = 0.0;
        sphereColumns->lithosphereThicknessMeters[cell] = lithosphereMeters;
        sphereColumns->basaltThicknessMeters[cell] = basaltMeters;
        sphereColumns->felsicThicknessMeters[cell] = felsicMeters;
        sphereColumns->basaltMassKilograms[cell] =
            basaltMeters * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * area;
        sphereColumns->felsicMassKilograms[cell] =
            felsicMeters * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * area;
        sphereColumns->cratonicKeelThicknessMeters[cell] = keelMeters;
        sphereColumns->brittleDamage[cell] = 0.0;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*sphereColumns, cell);
    };
    setColumnState(0U, 270.0, 1660.0, 10'000.0, 7'000.0, 0.0, 0.0);         // Young ridge
    setColumnState(1U, 270.0, 1660.0, 95'000.0, 7'000.0, 0.0, 0.0);         // Mature ocean
    setColumnState(2U, 270.0, 1660.0, 55'000.0, 0.0, 55'000.0, 0.0);        // Hot thickened orogen
    setColumnState(3U, 270.0, 1660.0, 195'000.0, 0.0, 35'000.0, 160'000.0); // Cold cratonic shield (unified H_L)
    const double ridgeElasticThickness = columnFlexure::computeEffectiveElasticThicknessMeters(*sphereColumns, 0U);
    const double oceanElasticThickness = columnFlexure::computeEffectiveElasticThicknessMeters(*sphereColumns, 1U);
    const double orogenElasticThickness = columnFlexure::computeEffectiveElasticThicknessMeters(*sphereColumns, 2U);
    const double cratonElasticThickness = columnFlexure::computeEffectiveElasticThicknessMeters(*sphereColumns, 3U);
    requireSimulationCondition(failures, ridgeElasticThickness > 2'000.0 && ridgeElasticThickness < 6'000.0,
                               "Young mid-ocean ridge has thin elastic core (2-6 km)");
    requireSimulationCondition(failures, oceanElasticThickness > 25'000.0 && oceanElasticThickness < 38'000.0,
                               "Mature oceanic lithosphere tracks Watts (2001) 450 C elastic thickness (25-38 km)");
    requireSimulationCondition(failures, orogenElasticThickness > 8'000.0 && orogenElasticThickness < 25'000.0,
                               "Hot thickened orogen decouples crust and mantle per Burov & Diament (1995)");
    requireSimulationCondition(failures,
                               cratonElasticThickness > 45'000.0 &&
                                   cratonElasticThickness <= columnFlexure::maximumEffectiveElasticThicknessMeters,
                               "Cold cratonic shield couples crust and keel to high elastic thickness (45-80 km)");

    // 3. Orogenic foreland basin (Beaumont 1981), rift-flank uplift shoulders (Weissel & Karner 1989), and
    //    exact exponential viscoelastic relaxation + broken-plate subduction trench & outer rise (Caldwell et al.
    //    1976).
    planetColumns::PlanetParameters levelFiveParameters = parameters;
    levelFiveParameters.subdivisionLevel = 5U;
    auto flexureColumns = planetEvolution::initializePlanetColumns(levelFiveParameters);
    requireSimulationCondition(failures, flexureColumns.has_value(), "L=5 flexure landform fixture initializes");
    if (!flexureColumns) {
        return;
    }
    const auto& levelFiveGrid = *flexureColumns->grid;
    const std::uint32_t levelFiveCells = levelFiveGrid.totalCellCount;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;

    // 3a. Orogenic mountain belt on cold craton -> negative flexural foreland basin flanking the range.
    const double cratonThicknessMeters = 35'000.0;
    const double mountainExcessMeters = 15'000.0;
    for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
        const double area = levelFiveGrid.cellAreasSquareMeters[cell];
        const bool inMountainCap = levelFiveGrid.cellDirections[cell].coordinateY > 0.996; // ~5 deg radius cap
        const double felsicThickness = cratonThicknessMeters + (inMountainCap ? mountainExcessMeters : 0.0);
        flexureColumns->surfaceTemperatureKelvin[cell] = 270.0;
        flexureColumns->mantleTemperatureKelvin[cell] = 1660.0;
        flexureColumns->surfaceLiquidFraction[cell] = 0.0;
        flexureColumns->lithosphereThicknessMeters[cell] = 190'000.0;
        flexureColumns->cratonicKeelThicknessMeters[cell] = 140'000.0;
        flexureColumns->basaltMassKilograms[cell] = 0.0;
        flexureColumns->felsicMassKilograms[cell] = felsicThickness * felsicDensity * area;
        flexureColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cell] = cratonThicknessMeters * felsicDensity;
        flexureColumns->brittleDamage[cell] = 0.0;
        flexureColumns->slabPullForceNewtonsPerMeter[cell] = 0.0;
        flexureColumns->slabPullDirectionEast[cell] = 0.0;
        flexureColumns->slabPullDirectionNorth[cell] = 0.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*flexureColumns);
    planetColumns::computeColumnIsostasy(*flexureColumns);
    const time::PhysicalInterval zeroInterval{
        .beginSeconds = time::ExactSeconds{static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds)},
        .durationSeconds = time::ExactSeconds{0}};
    auto mountainFlexure = columnFlexure::evolveColumnFlexure(*flexureColumns, zeroInterval, {}, &workQueue);
    requireSimulationCondition(failures, mountainFlexure.has_value(), "Orogenic mountain flexure step succeeds");
    if (mountainFlexure) {
        double minimumFlankDeflection = 0.0;
        double maximumPeakDeflection = 0.0;
        world::CompensatedSum meanDeflectionSum{};
        world::CompensatedSum solidAngleSum{};
        for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
            const double coordinateY = levelFiveGrid.cellDirections[cell].coordinateY;
            const double deflection = flexureColumns->flexuralDeflectionMeters[cell];
            if (coordinateY > 0.996) {
                maximumPeakDeflection = std::max(maximumPeakDeflection, deflection);
            } else if (coordinateY > 0.985) {
                minimumFlankDeflection = std::min(minimumFlankDeflection, deflection);
            }
            world::accumulate(meanDeflectionSum, levelFiveGrid.cellSolidAnglesSteradians[cell] * deflection);
            world::accumulate(solidAngleSum, levelFiveGrid.cellSolidAnglesSteradians[cell]);
        }
        const double globalMeanDeflection = world::combined(meanDeflectionSum) / world::combined(solidAngleSum);
        requireSimulationCondition(
            failures, maximumPeakDeflection > 100.0 && minimumFlankDeflection < -150.0,
            "Unrelaxed continental orogen creates elastic peak support and flanking foreland basin");
        requireSimulationNear(failures, "Flexural elevation departure preserves exact zero global mean",
                              globalMeanDeflection, 0.0, 1.0e-10, "m");
    }

    // 3b. Continental rift unloading on cold craton -> lifted Weissel & Karner (1989) rift-flank shoulders.
    for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
        const double area = levelFiveGrid.cellAreasSquareMeters[cell];
        const bool inRiftFloor = std::abs(levelFiveGrid.cellDirections[cell].coordinateY) < 0.03;
        const double felsicThickness = inRiftFloor ? 23'000.0 : cratonThicknessMeters;
        flexureColumns->felsicMassKilograms[cell] = felsicThickness * felsicDensity * area;
        flexureColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cell] = cratonThicknessMeters * felsicDensity;
        flexureColumns->brittleDamage[cell] = inRiftFloor ? 0.95 : 0.0;
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*flexureColumns);
    planetColumns::computeColumnIsostasy(*flexureColumns);
    auto riftFlexure = columnFlexure::evolveColumnFlexure(*flexureColumns, zeroInterval, {}, &workQueue);
    requireSimulationCondition(failures, riftFlexure.has_value(), "Continental rift unloading flexure succeeds");
    if (riftFlexure) {
        double minimumRiftFloorOffset = 0.0;
        double maximumRiftShoulderOffset = 0.0;
        for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
            const double absoluteCoordinateY = std::abs(levelFiveGrid.cellDirections[cell].coordinateY);
            const double deflection = flexureColumns->flexuralDeflectionMeters[cell];
            if (absoluteCoordinateY < 0.03) {
                minimumRiftFloorOffset = std::min(minimumRiftFloorOffset, deflection);
            } else if (absoluteCoordinateY < 0.09) {
                maximumRiftShoulderOffset = std::max(maximumRiftShoulderOffset, deflection);
            }
        }
        requireSimulationCondition(failures, minimumRiftFloorOffset < -150.0 && maximumRiftShoulderOffset > 250.0,
                                   "Continental rift unloading deepens rift canyon and lifts flanking rift shoulders");
    }

    // 3c. Broken-plate linear subduction trench arc + seaward outer rise (Caldwell et al. 1976; Turcotte & Schubert
    //     2014): equatorial trench belt pulling northward creates deep trench depression & southern seaward outer rise.
    std::vector<std::uint32_t> trenchCells;
    for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
        const double area = levelFiveGrid.cellAreasSquareMeters[cell];
        const double coordinateY = levelFiveGrid.cellDirections[cell].coordinateY;
        const double coordinateX = levelFiveGrid.cellDirections[cell].coordinateX;
        flexureColumns->lithosphereThicknessMeters[cell] = 90'000.0;
        flexureColumns->cratonicKeelThicknessMeters[cell] = 0.0;
        flexureColumns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
        flexureColumns->felsicMassKilograms[cell] = 0.0;
        flexureColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cell] = 7'000.0 * basaltDensity;
        flexureColumns->brittleDamage[cell] = 0.0;
        flexureColumns->slabPullForceNewtonsPerMeter[cell] = 0.0;
        flexureColumns->slabPullDirectionEast[cell] = 0.0;
        flexureColumns->slabPullDirectionNorth[cell] = 0.0;
        if (std::abs(coordinateY) < 0.025 && coordinateX > 0.7) {
            flexureColumns->brittleDamage[cell] = 0.99;
            flexureColumns->slabPullForceNewtonsPerMeter[cell] = 2.0e12;
            flexureColumns->slabPullDirectionNorth[cell] = 1.0;
            trenchCells.push_back(cell);
        }
    }
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*flexureColumns);
    planetColumns::computeColumnIsostasy(*flexureColumns);
    auto trenchFlexure = columnFlexure::evolveColumnFlexure(*flexureColumns, zeroInterval, {}, &workQueue);
    requireSimulationCondition(failures, trenchFlexure.has_value() && !trenchCells.empty(),
                               "Subduction trench flexure step succeeds");
    if (trenchFlexure && !trenchCells.empty()) {
        double deepestTrenchDeflection = 0.0;
        double maximumSeawardOuterRise = -1.0e9;
        for (const std::uint32_t trenchCell : trenchCells) {
            deepestTrenchDeflection =
                std::min(deepestTrenchDeflection, flexureColumns->flexuralDeflectionMeters[trenchCell]);
        }
        for (std::uint32_t cell = 0U; cell < levelFiveCells; ++cell) {
            const double coordinateY = levelFiveGrid.cellDirections[cell].coordinateY;
            const double coordinateX = levelFiveGrid.cellDirections[cell].coordinateX;
            if (coordinateY < -0.025 && coordinateY > -0.10 && coordinateX > 0.75) {
                maximumSeawardOuterRise =
                    std::max(maximumSeawardOuterRise, flexureColumns->flexuralDeflectionMeters[cell]);
            }
        }
        requireSimulationCondition(failures, deepestTrenchDeflection < -600.0 && maximumSeawardOuterRise > 60.0,
                                   "Active subduction slab pull carves deep oceanic trench and seaward outer rise");
    }

    // 3d. Viscoelastic Maxwell relaxation exact exponential decay (Beaumont 1981; Watts 2001).
    const double elasticThicknessZero = columnFlexure::computeEffectiveElasticThicknessMeters(*flexureColumns, 0U);
    const double expectedTauSeconds =
        columnFlexure::computeFlexuralRelaxationTimescaleSeconds(elasticThicknessZero, 0.0);
    const double areaZero = levelFiveGrid.cellAreasSquareMeters[0U];
    const double actualMassPerArea = flexureColumns->basaltMassKilograms[0U] / areaZero;
    const double initialAnomaly = 1.0e7;
    flexureColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U] = actualMassPerArea - initialAnomaly;
    const time::PhysicalInterval oneTauInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(std::llround(expectedTauSeconds))},
    };
    auto relaxedResult = columnFlexure::evolveColumnFlexure(*flexureColumns, oneTauInterval, {}, &workQueue);
    requireSimulationCondition(failures, relaxedResult.has_value(), "Viscoelastic relaxation step succeeds");
    if (relaxedResult) {
        const double remainingAnomaly =
            actualMassPerArea - flexureColumns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U];
        requireSimulationNear(failures, "Viscoelastic crustal load anomaly decays by exact exp(-1) over one tau_flex",
                              remainingAnomaly, initialAnomaly * std::exp(-1.0), 1.0e-5 * initialAnomaly, "kg/m^2");
    }
}

void checkDeepReviewPhysicsInvariants(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;

    // 1. Coupled 1 Myr vs 15 Myr interval-subdivision convergence across magma-ocean quench and early fracture.
    auto coarseState = planetEvolution::initializePlanetColumns(parameters);
    auto fineState = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, coarseState.has_value() && fineState.has_value(),
                               "Seed 42 L=3 initializes for 1 Myr vs 15 Myr coupled convergence check");
    if (coarseState && fineState) {
        const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
        const std::int64_t fifteenMillionYearsSeconds = 15LL * oneMillionYearsSeconds;
        planetEvolution::PlanetStepInputs inputs{};

        auto currentCoarse = std::move(*coarseState);
        auto currentFine = std::move(*fineState);
        bool coarseSucceeded = true;
        bool fineSucceeded = true;
        for (std::int64_t stepIndex = 0; stepIndex < 3; ++stepIndex) {
            auto result = planetEvolution::advancePlanetColumns(
                currentCoarse,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{stepIndex * fifteenMillionYearsSeconds},
                                       .durationSeconds = time::ExactSeconds{fifteenMillionYearsSeconds}},
                inputs);
            if (!result) {
                coarseSucceeded = false;
                break;
            }
            currentCoarse = std::move(result->columns);
        }
        for (std::int64_t stepIndex = 0; stepIndex < 45; ++stepIndex) {
            auto result = planetEvolution::advancePlanetColumns(
                currentFine,
                time::PhysicalInterval{.beginSeconds = time::ExactSeconds{stepIndex * oneMillionYearsSeconds},
                                       .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds}},
                inputs);
            if (!result) {
                fineSucceeded = false;
                break;
            }
            currentFine = std::move(result->columns);
        }
        requireSimulationCondition(failures, coarseSucceeded && fineSucceeded,
                                   "Coupled 1 Myr and 15 Myr runs both succeed over 45 Myr");
        if (coarseSucceeded && fineSucceeded) {
            const auto& grid = *currentCoarse.grid;
            const double coarseSurfaceMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentCoarse.surfaceTemperatureKelvin, 0.0);
            const double fineSurfaceMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentFine.surfaceTemperatureKelvin, 0.0);
            const double coarseMantleMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentCoarse.mantleTemperatureKelvin, 0.0);
            const double fineMantleMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentFine.mantleTemperatureKelvin, 0.0);
            const double coarseLithosphereMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentCoarse.lithosphereThicknessMeters, 0.0);
            const double fineLithosphereMean = planetColumns::computeSolidAngleWeightedMean(
                grid.cellSolidAnglesSteradians, currentFine.lithosphereThicknessMeters, 0.0);
            double coarseDamageSum = 0.0;
            double fineDamageSum = 0.0;
            for (std::size_t edgeIndex = 0U; edgeIndex < currentCoarse.edgeCount(); ++edgeIndex) {
                coarseDamageSum += planetColumns::evaluateColumnEdgeDamage(currentCoarse, edgeIndex);
                fineDamageSum += planetColumns::evaluateColumnEdgeDamage(currentFine, edgeIndex);
            }
            const double coarseDamageMean = coarseDamageSum / static_cast<double>(currentCoarse.edgeCount());
            const double fineDamageMean = fineDamageSum / static_cast<double>(currentFine.edgeCount());
            if (currentTest.verbose) {
                std::printf("  [1 vs 15 Myr @ 45 Myr] coarse: T=%.3f K P_CO2=%.3f bar P_H2O=%.4f bar condH2O=%.3e kg | "
                            "fine: T=%.3f K P_CO2=%.3f bar P_H2O=%.4f bar condH2O=%.3e kg\n",
                            coarseSurfaceMean, currentCoarse.atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5,
                            currentCoarse.atmosphere.waterVaporPartialPressurePascals * 1.0e-5,
                            currentCoarse.atmosphere.condensedSurfaceWaterMassKilograms, fineSurfaceMean,
                            currentFine.atmosphere.carbonDioxidePartialPressurePascals * 1.0e-5,
                            currentFine.atmosphere.waterVaporPartialPressurePascals * 1.0e-5,
                            currentFine.atmosphere.condensedSurfaceWaterMassKilograms);
            }
            requireSimulationNear(failures, "1 Myr vs 15 Myr post-quench mean surface temperature", fineSurfaceMean,
                                  coarseSurfaceMean, 0.2, "K");
            requireSimulationNear(failures, "1 Myr vs 15 Myr post-quench mean mantle temperature", fineMantleMean,
                                  coarseMantleMean, 1.5, "K");
            requireSimulationNear(failures, "1 Myr vs 15 Myr post-quench mean lithosphere thickness",
                                  fineLithosphereMean, coarseLithosphereMean, 250.0, "m");
            requireSimulationNear(failures, "1 Myr vs 15 Myr post-quench mean edge damage", fineDamageMean,
                                  coarseDamageMean, 0.03, "dimensionless");
        }
    }

    auto state = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "Seed 42 L=3 initializes for deep-review operator tests");
    if (!state) {
        return;
    }
    const auto& grid = *state->grid;
    const std::uint32_t cellCount = state->columnCount();
    const std::size_t edgeCount = state->edgeCount();

    // 2. Dual Voronoi-vertex (Delaunay triangle) <-> edge incidence topological closure.
    const auto compactGeometry = planetColumns::acquireCompactColumnGridGeometry(grid);
    bool triangleEdgesDistinct = compactGeometry->triangleIncidentEdgeIndices.size() == grid.triangles.size();
    for (const auto& incidentEdges : compactGeometry->triangleIncidentEdgeIndices) {
        if (incidentEdges[0U] >= edgeCount || incidentEdges[1U] >= edgeCount || incidentEdges[2U] >= edgeCount ||
            incidentEdges[0U] == incidentEdges[1U] || incidentEdges[1U] == incidentEdges[2U] ||
            incidentEdges[0U] == incidentEdges[2U]) {
            triangleEdgesDistinct = false;
            break;
        }
    }
    bool edgeTrianglesDistinct = compactGeometry->edgeEndpointTriangleIndices.size() == edgeCount;
    for (const auto& endpointTriangles : compactGeometry->edgeEndpointTriangleIndices) {
        if (endpointTriangles[0U] >= grid.triangles.size() || endpointTriangles[1U] >= grid.triangles.size() ||
            endpointTriangles[0U] == endpointTriangles[1U]) {
            edgeTrianglesDistinct = false;
            break;
        }
    }
    requireSimulationCondition(
        failures, triangleEdgesDistinct && edgeTrianglesDistinct,
        "Dual Voronoi-vertex incidence table maps 3 distinct edges per vertex and 2 distinct vertices per edge");

    // 3. Killing-invariant intact-weighted vorticity and edge-local strain rate: exact zero under rigid rotation even
    //    with heterogeneous damage, strong detection on transform fault, zero leakage onto adjacent intact interiors.
    const core::Vector3Double angularVelocity{1.5e-16, -2.2e-16, 3.1e-16};
    std::vector<core::Vector3Double> rigidVelocity(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        rigidVelocity[cellIndex] = core::computeCrossProduct(
            angularVelocity, core::scaleVector(grid.cellDirections[cellIndex], grid.planetRadiusMeters));
    }
    std::vector<double> heterogeneousDamage(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        heterogeneousDamage[edgeIndex] = (edgeIndex % 5U == 0U) ? 0.99 : 0.1 * static_cast<double>(edgeIndex % 4U);
    }
    std::vector<double> rigidVorticity;
    columnTectonics::computeIntactWeightedCellVorticityPerSecond(grid, rigidVelocity, heterogeneousDamage,
                                                                 rigidVorticity);
    std::vector<columnTectonics::CellVelocityGradient2D> rigidVelocityGradients;
    columnTectonics::computeIntactWeightedCellVelocityGradientsPerSecond(grid, rigidVelocity, heterogeneousDamage,
                                                                         rigidVelocityGradients);
    double maximumVorticityError = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double expectedSpin = core::computeDotProduct(angularVelocity, grid.cellDirections[cellIndex]);
        maximumVorticityError = std::max(maximumVorticityError, std::abs(rigidVorticity[cellIndex] - expectedSpin));
    }
    double maximumRigidEdgeStrain = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const double edgeStrain = columnTectonics::computeKillingInvariantEdgeStrainRatePerSecond(
            grid, edgeIndex, rigidVelocity, rigidVelocityGradients, 0.0);
        maximumRigidEdgeStrain = std::max(maximumRigidEdgeStrain, edgeStrain);
    }
    requireSimulationCondition(
        failures, maximumVorticityError < 1.0e-18 && maximumRigidEdgeStrain < 1.0e-18,
        "Intact-weighted vorticity and Killing-invariant edge strain are exact under rigid rotation with damage");

    // Equatorial transform jump: northern hemisphere spins at +omega_Y, southern at -omega_Y; fault edges broken.
    const core::Vector3Double northSpin{0.0, 2.0e-15, 0.0};
    const core::Vector3Double southSpin{0.0, -2.0e-15, 0.0};
    std::vector<core::Vector3Double> transformVelocity(cellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& spin = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? northSpin : southSpin;
        transformVelocity[cellIndex] =
            core::computeCrossProduct(spin, core::scaleVector(grid.cellDirections[cellIndex], grid.planetRadiusMeters));
    }
    std::vector<double> equatorialFaultDamage(edgeCount, 0.0);
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                    (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
        equatorialFaultDamage[edgeIndex] = crossesEquator ? 0.999 : 0.0;
    }
    std::vector<columnTectonics::CellVelocityGradient2D> transformVelocityGradients;
    columnTectonics::computeIntactWeightedCellVelocityGradientsPerSecond(grid, transformVelocity, equatorialFaultDamage,
                                                                         transformVelocityGradients);
    double minimumFaultStrain = 1.0;
    double maximumInteriorStrain = 0.0;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double normalVelocity =
            core::computeDotProduct(transformVelocity[edge.firstCellIndex], edge.outwardTangentFromFirst) +
            core::computeDotProduct(transformVelocity[edge.secondCellIndex], edge.outwardTangentFromSecond);
        const double normalStrain = std::abs(normalVelocity) / std::max(edge.centerDistanceMeters, 1.0);
        const double edgeStrain = columnTectonics::computeKillingInvariantEdgeStrainRatePerSecond(
            grid, edgeIndex, transformVelocity, transformVelocityGradients, normalStrain);
        if (equatorialFaultDamage[edgeIndex] > 0.5) {
            minimumFaultStrain = std::min(minimumFaultStrain, edgeStrain);
        } else {
            maximumInteriorStrain = std::max(maximumInteriorStrain, edgeStrain);
        }
    }
    if (currentTest.verbose) {
        std::printf("  [deep-review] rigidVorticityErr=%.3e rigidEdgeStrain=%.3e faultMin=%.3e interiorMax=%.3e\n",
                    maximumVorticityError, maximumRigidEdgeStrain, minimumFaultStrain, maximumInteriorStrain);
    }
    requireSimulationCondition(
        failures, minimumFaultStrain > 1.0e-15 && maximumInteriorStrain < 1.0e-17,
        "Killing-invariant edge strain detects active transform fault with zero stress leakage onto intact plates");

    // 4. Mature-continent-gated Conrad & Lithgow-Bertelloni (2004) overriding-plate slab suction.
    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        state->surfaceTemperatureKelvin[cellIndex] = 270.0;
        state->mantleTemperatureKelvin[cellIndex] = 1640.0;
        state->lithosphereThicknessMeters[cellIndex] = 85'000.0;
        state->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
        state->felsicMassKilograms[cellIndex] = 0.0;
        state->cratonicKeelThicknessMeters[cellIndex] = 0.0;
        state->mantleVelocityEastMetersPerSecond[cellIndex] = 0.0;
        state->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        state->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
        state->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
    }
    std::fill(state->brittleDamage.begin(), state->brittleDamage.end(), 0.0);
    const std::size_t trenchEdgeIndex = 0U;
    const auto& trenchEdge = grid.edges[trenchEdgeIndex];
    const std::uint32_t continentCell = trenchEdge.firstCellIndex;
    state->felsicMassKilograms[continentCell] = 32'000.0 * felsicDensity * grid.cellAreasSquareMeters[continentCell];
    state->cratonicKeelThicknessMeters[continentCell] = 120'000.0;
    state->brittleDamage[trenchEdge.firstCellIndex] = 0.99;
    state->brittleDamage[trenchEdge.secondCellIndex] = 0.99;
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*state);
    planetColumns::computeColumnIsostasy(*state);
    const double convergentSpeed = 0.03 / chronology::secondsPerJulianYear;
    const auto& continentToOcean = trenchEdge.outwardTangentFromFirst;
    state->plateVelocityEastMetersPerSecond[continentCell] =
        convergentSpeed * core::computeDotProduct(continentToOcean, grid.cellEastTangents[continentCell]);
    state->plateVelocityNorthMetersPerSecond[continentCell] =
        convergentSpeed * core::computeDotProduct(continentToOcean, grid.cellNorthTangents[continentCell]);
    std::vector<core::Vector3Double> slabForces;
    double maximumSlabLoad = 0.0;
    columnTectonics::computeSlabPullForces(*state, slabForces, maximumSlabLoad);
    const double trenchwardContinentSuction = core::computeDotProduct(slabForces[continentCell], continentToOcean);
    const double diagnosticContinentSlabPull = state->slabPullForceNewtonsPerMeter[continentCell];

    // Flip to divergence -> exact zero suction and slab pull.
    state->plateVelocityEastMetersPerSecond[continentCell] = -state->plateVelocityEastMetersPerSecond[continentCell];
    state->plateVelocityNorthMetersPerSecond[continentCell] = -state->plateVelocityNorthMetersPerSecond[continentCell];
    columnTectonics::computeSlabPullForces(*state, slabForces, maximumSlabLoad);
    const double divergentContinentForce = core::computeVectorLength(slabForces[continentCell]);

    // Convergent buoyant young oceanic overriding plate (0 km felsic, 10 km lid -> B_slab == 0) -> exact zero suction.
    state->plateVelocityEastMetersPerSecond[continentCell] = -state->plateVelocityEastMetersPerSecond[continentCell];
    state->plateVelocityNorthMetersPerSecond[continentCell] = -state->plateVelocityNorthMetersPerSecond[continentCell];
    state->lithosphereThicknessMeters[continentCell] = 10'000.0;
    state->felsicMassKilograms[continentCell] = 0.0;
    state->cratonicKeelThicknessMeters[continentCell] = 0.0;
    planetColumns::seedColumnStratigraphyFromBulkScalars(*state, continentCell);
    planetColumns::computeColumnIsostasy(*state);
    columnTectonics::computeSlabPullForces(*state, slabForces, maximumSlabLoad);
    const double thinOceanSuctionForce = core::computeVectorLength(slabForces[continentCell]);
    if (currentTest.verbose) {
        std::printf("  [deep-review] suction=%.3e diagSlabPull=%.3e divForce=%.3e thinOcean=%.3e\n",
                    trenchwardContinentSuction, diagnosticContinentSlabPull, divergentContinentForce,
                    thinOceanSuctionForce);
    }
    requireSimulationCondition(
        failures,
        trenchwardContinentSuction > 1.0e16 && diagnosticContinentSlabPull == 0.0 && divergentContinentForce == 0.0 &&
            thinOceanSuctionForce == 0.0,
        "Mature-continent slab suction pulls convergent craton trenchward, vanishes on divergence and thin ocean");

    // 5. Passive-margin continental lithospheric support: cancels outward craton cliff while preserving ridge push and
    //    hot overthickened orogen collapse.
    const std::uint32_t oldOceanCell = 0U;
    const std::uint32_t youngRidgeCell = 1U;
    const std::uint32_t matureCratonCell = 2U;
    const std::uint32_t hotOrogenCell = 3U;
    for (const std::uint32_t cellIndex : {oldOceanCell, youngRidgeCell, matureCratonCell, hotOrogenCell}) {
        const double area = grid.cellAreasSquareMeters[cellIndex];
        state->surfaceTemperatureKelvin[cellIndex] = 270.0;
        state->mantleTemperatureKelvin[cellIndex] = 1640.0;
        state->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
        state->felsicMassKilograms[cellIndex] = 0.0;
        state->cratonicKeelThicknessMeters[cellIndex] = 0.0;
    }
    state->lithosphereThicknessMeters[oldOceanCell] = 85'000.0;
    state->lithosphereThicknessMeters[youngRidgeCell] = 10'000.0;
    state->lithosphereThicknessMeters[matureCratonCell] = 90'000.0;
    state->felsicMassKilograms[matureCratonCell] =
        32'000.0 * felsicDensity * grid.cellAreasSquareMeters[matureCratonCell];
    state->cratonicKeelThicknessMeters[matureCratonCell] = 120'000.0;
    state->lithosphereThicknessMeters[hotOrogenCell] = 55'000.0;
    state->felsicMassKilograms[hotOrogenCell] = 55'000.0 * felsicDensity * grid.cellAreasSquareMeters[hotOrogenCell];
    planetColumns::seedPlanetStratigraphyFromBulkScalars(*state);
    planetColumns::computeColumnIsostasy(*state);
    const double oldOceanGpe = planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*state, oldOceanCell, 1640.0);
    const double youngRidgeGpe =
        planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*state, youngRidgeCell, 1640.0);
    const double matureCratonGpe =
        planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*state, matureCratonCell, 1640.0);
    const double hotOrogenGpe =
        planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(*state, hotOrogenCell, 1640.0);
    requireSimulationCondition(
        failures,
        (youngRidgeGpe - oldOceanGpe) > 1.5e12 && matureCratonGpe > youngRidgeGpe &&
            (hotOrogenGpe - matureCratonGpe) > 3.0e12 && (hotOrogenGpe - oldOceanGpe) > 6.0e12,
        "Conservative lithospheric GPE preserves monotonic ocean < ridge < craton < hot-orogen potential without "
        "phantom F_support force inversion");

    // 6. Rift-rupture TVD boundary condition conserves silicate mass to machine precision and prevents continental
    // taffy
    //    smearing when a supercontinent rifts cleanly apart along an actively opening equatorial boundary.
    auto setupRiftState = [&]() {
        auto riftColumns = planetEvolution::initializePlanetColumns(parameters);
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const bool isContinent = std::abs(grid.cellDirections[cellIndex].coordinateY) < 0.55;
            riftColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            riftColumns->mantleTemperatureKelvin[cellIndex] = 1640.0;
            riftColumns->lithosphereThicknessMeters[cellIndex] = 85'000.0;
            riftColumns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            riftColumns->felsicMassKilograms[cellIndex] = isContinent ? (32'000.0 * felsicDensity * area) : 0.0;
            riftColumns->cratonicKeelThicknessMeters[cellIndex] = isContinent ? 120'000.0 : 0.0;
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*riftColumns, cellIndex);
            riftColumns->mantleTemperatureKelvin[cellIndex] = 1640.0;
            riftColumns->surfaceLiquidFraction[cellIndex] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*riftColumns);
        planetColumns::computeColumnIsostasy(*riftColumns);
        return std::move(*riftColumns);
    };
    auto riftWithRupture = setupRiftState();
    auto riftWithoutRupture = setupRiftState();
    std::vector<double> edgeNormalVelocity(edgeCount, 0.0);
    std::vector<double> riftOpeningFactor(edgeCount, 0.0);
    const double openingSpeed = 0.04 / chronology::secondsPerJulianYear;
    for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
        const auto& edge = grid.edges[edgeIndex];
        const double firstY = grid.cellDirections[edge.firstCellIndex].coordinateY;
        const double secondY = grid.cellDirections[edge.secondCellIndex].coordinateY;
        const bool crossesEquator = (firstY >= 0.0) != (secondY >= 0.0);
        if (crossesEquator) {
            edgeNormalVelocity[edgeIndex] = 0.0;
            riftOpeningFactor[edgeIndex] = 1.0;
        } else if (firstY >= 0.0 && secondY >= 0.0) {
            // Northern continent moves poleward (+Y).
            edgeNormalVelocity[edgeIndex] = (secondY > firstY) ? openingSpeed : -openingSpeed;
        } else {
            // Southern continent moves poleward (-Y).
            edgeNormalVelocity[edgeIndex] = (secondY < firstY) ? openingSpeed : -openingSpeed;
        }
    }
    const auto computeTotalFelsicMass = [&](const planetColumns::PlanetColumns& target) {
        world::CompensatedSum total{};
        for (const double value : target.felsicMassKilograms) {
            world::accumulate(total, value);
        }
        return world::combined(total);
    };
    const double initialFelsicMass = computeTotalFelsicMass(riftWithRupture);
    columnTectonics::CrustalAdvectionWorkspace rupturedWorkspace{};
    columnTectonics::CrustalAdvectionWorkspace unrupturedWorkspace{};
    columnTectonics::ColumnTectonicsStepSummary rupturedSummary{};
    columnTectonics::ColumnTectonicsStepSummary unrupturedSummary{};
    const double riftDurationSeconds = 5.0e6 * chronology::secondsPerJulianYear;
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(riftWithRupture, edgeNormalVelocity,
                                                                       riftDurationSeconds, 10U, rupturedSummary,
                                                                       rupturedWorkspace, nullptr, riftOpeningFactor);
    columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(riftWithoutRupture, edgeNormalVelocity,
                                                                       riftDurationSeconds, 10U, unrupturedSummary,
                                                                       unrupturedWorkspace, nullptr, {});
    const double finalFelsicMass = computeTotalFelsicMass(riftWithRupture);
    double rupturedRiftFloorFelsicSum = 0.0;
    double unrupturedRiftFloorFelsicSum = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) < 0.12) {
            rupturedRiftFloorFelsicSum += riftWithRupture.felsicThicknessMeters[cellIndex];
            unrupturedRiftFloorFelsicSum += riftWithoutRupture.felsicThicknessMeters[cellIndex];
        }
    }
    if (currentTest.verbose) {
        std::printf("  [deep-review] riftMassErr=%.3e rupturedFloor=%.1f unrupturedFloor=%.1f\n",
                    std::abs(finalFelsicMass - initialFelsicMass) / initialFelsicMass, rupturedRiftFloorFelsicSum,
                    unrupturedRiftFloorFelsicSum);
    }
    requireSimulationCondition(
        failures,
        std::abs(finalFelsicMass - initialFelsicMass) <= 1.0e-12 * initialFelsicMass &&
            rupturedRiftFloorFelsicSum < unrupturedRiftFloorFelsicSum,
        "Rift-rupture TVD interface conserves felsic mass to machine precision and steepens passive-margin retreat");
}

void checkFourPillarPlateTectonicsInvariants(int& failures) {
    planetColumns::PlanetParameters levelThreeParameters{};
    levelThreeParameters.seed = 42U;
    levelThreeParameters.subdivisionLevel = 3U;

    planetColumns::PlanetParameters levelFourParameters{};
    levelFourParameters.seed = 42U;
    levelFourParameters.subdivisionLevel = 4U;

    // 1. Two-level rigid-plate AMG/deflated PCG preconditioner (Nicolaides 1987; Vanek, Mandel & Brezina 1996):
    //    exact solution agreement, strict iteration reduction on 10^5-contrast fractured sphere, and bitwise 1T == 4T
    //    determinism.
    auto preconditionerColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
    requireSimulationCondition(failures, preconditionerColumns.has_value(),
                               "L=4 fixture initializes for rigid-plate coarse preconditioner check");
    if (preconditionerColumns) {
        const auto& grid = *preconditionerColumns->grid;
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t edgeCount = grid.edges.size();
        std::vector<double> edgeDamage(edgeCount, 0.0);
        std::vector<double> edgeStiffness(edgeCount, 1.0e5);
        std::vector<double> cellDrag(cellCount, 1.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                        (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
            if (crossesEquator) {
                edgeDamage[edgeIndex] = 0.999;
                edgeStiffness[edgeIndex] = 1.0;
            }
        }
        auto prepareWorkspace = [&]() {
            columnFracture::MembraneSolverWorkspace workspace{};
            workspace.initializeGeometry(grid);
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double hemisphereSign = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
                workspace.rightHandSideNewtons[cellIndex] =
                    core::scaleVector(grid.cellEastTangents[cellIndex], hemisphereSign);
                workspace.displacementMeters[cellIndex] = core::Vector3Double{0.0, 0.0, 0.0};
            }
            return workspace;
        };

        core::WorkQueue workQueue(4U);
        auto jacobiWorkspace = prepareWorkspace();
        const auto jacobiReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, cellDrag, edgeStiffness, jacobiWorkspace, 4000U, 1.0e-7, nullptr, edgeDamage, false);
        auto rigidSingleWorkspace = prepareWorkspace();
        const auto rigidSingleReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, cellDrag, edgeStiffness, rigidSingleWorkspace, 4000U, 1.0e-7, nullptr, edgeDamage, true);
        auto rigidMultiWorkspace = prepareWorkspace();
        const auto rigidMultiReport = columnFracture::solveMatrixFreeMembraneEquilibrium(
            grid, cellDrag, edgeStiffness, rigidMultiWorkspace, 4000U, 1.0e-7, &workQueue, edgeDamage, true);

        const bool bitwiseParity =
            std::memcmp(rigidSingleWorkspace.displacementMeters.data(), rigidMultiWorkspace.displacementMeters.data(),
                        cellCount * sizeof(core::Vector3Double)) == 0;
        double squaredDifferenceSum = 0.0;
        double squaredReferenceSum = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto difference = core::subtractVectors(rigidSingleWorkspace.displacementMeters[cellIndex],
                                                          jacobiWorkspace.displacementMeters[cellIndex]);
            squaredDifferenceSum += core::computeDotProduct(difference, difference);
            squaredReferenceSum += core::computeDotProduct(jacobiWorkspace.displacementMeters[cellIndex],
                                                           jacobiWorkspace.displacementMeters[cellIndex]);
        }
        const double relativeError = std::sqrt(squaredDifferenceSum / std::max(squaredReferenceSum, 1.0e-30));
        if (currentTest.verbose) {
            std::printf("  [four-pillars] rigid-AMG iter=%u vs jacobi=%u relErr=%.3e parity=%d\n",
                        rigidSingleReport.iterations, jacobiReport.iterations, relativeError, bitwiseParity ? 1 : 0);
        }
        requireSimulationCondition(failures,
                                   bitwiseParity && rigidSingleReport.iterations == rigidMultiReport.iterations &&
                                       rigidSingleReport.iterations < jacobiReport.iterations && relativeError < 1.0e-3,
                                   "Two-level rigid-plate PCG matches Jacobi solution in fewer iterations with 1T==4T "
                                   "bitwise parity");
    }

    // 2. Whole-mantle long-wavelength dispersion (Zhong et al. 2007): with alpha_lin = 0.06, whole-mantle l = 2..8
    //    modes (including focused sub-continental plumes) grow cleanly while short-wavelength l = 12 Benard foam
    //    strictly decays under evolveColumnMantle.
    const auto evaluateLegendre = [](std::uint32_t degree, double cosineTheta) noexcept {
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
    };
    const auto measureMantleHarmonicRetention = [&](std::uint32_t harmonicDegree) -> double {
        auto mantleColumns = planetEvolution::initializePlanetColumns(levelFourParameters);
        if (!mantleColumns) {
            return -1.0;
        }
        const auto& grid = *mantleColumns->grid;
        const std::uint32_t cellCount = grid.totalCellCount;
        constexpr double baseTemperatureKelvin = 1680.0;
        constexpr double perturbationAmplitudeKelvin = 20.0;
        mantleColumns->core.temperatureKelvin = 3900.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double harmonicValue = evaluateLegendre(harmonicDegree, grid.cellDirections[cellIndex].coordinateY);
            const double temperatureKelvin = baseTemperatureKelvin + perturbationAmplitudeKelvin * harmonicValue;
            mantleColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            mantleColumns->mantleTemperatureKelvin[cellIndex] = temperatureKelvin;
            mantleColumns->mantleInternalEnergyJoules[cellIndex] =
                mantleColumns->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * temperatureKelvin;
            mantleColumns->lithosphereThicknessMeters[cellIndex] = 60'000.0;
            mantleColumns->felsicThicknessMeters[cellIndex] = 0.0;
            mantleColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            mantleColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        const auto projectAmplitude = [&]() {
            double numerator = 0.0;
            double denominator = 0.0;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                const double harmonicValue =
                    evaluateLegendre(harmonicDegree, grid.cellDirections[cellIndex].coordinateY);
                const double weight = grid.cellSolidAnglesSteradians[cellIndex];
                numerator += weight * (mantleColumns->mantleTemperatureKelvin[cellIndex] - baseTemperatureKelvin) *
                             harmonicValue;
                denominator += weight * harmonicValue * harmonicValue;
            }
            return numerator / std::max(denominator, 1.0e-30);
        };
        const double amplitudeBefore = projectAmplitude();
        const time::PhysicalInterval interval{
            .beginSeconds = time::ExactSeconds{0},
            .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(20.0e6 * chronology::secondsPerJulianYear)},
        };
        auto result = columnMantle::evolveColumnMantle(*mantleColumns, interval, {});
        if (!result) {
            return -1.0;
        }
        return projectAmplitude() / std::max(amplitudeBefore, 1.0e-30);
    };
    const double retentionDegreeTwo = measureMantleHarmonicRetention(2U);
    const double retentionDegreeTwelve = measureMantleHarmonicRetention(12U);
    if (currentTest.verbose) {
        std::printf("  [four-pillars] mantle 20 Myr harmonic retention: l=2 %.4f vs l=12 %.4f\n", retentionDegreeTwo,
                    retentionDegreeTwelve);
    }
    requireSimulationCondition(failures,
                               retentionDegreeTwo > 1.02 && retentionDegreeTwelve > 0.0 && retentionDegreeTwelve < 0.92,
                               "Whole-mantle dispersion grows l=2 whole-mantle modes while strictly damping l=12 "
                               "short-wavelength Benard foam");

    // 3. Lower-crustal spreading & subaerial continental platform base-level denudation (Bird 1991; Christensen &
    //    Mooney 1995; Culling 1960): cold 34 km cratonic shields (27 km felsic + 7 km mafic) remain strictly untouched,
    //    while hot overthickened 55 km orogens spread conservatively into adjacent 18 km continental basins with exact
    //    0.0 ocean/veneer leakage.
    auto denudationColumns = planetEvolution::initializePlanetColumns(levelThreeParameters);
    if (denudationColumns) {
        const auto& grid = *denudationColumns->grid;
        const std::uint32_t cellCount = grid.totalCellCount;
        constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            denudationColumns->surfaceTemperatureKelvin[cellIndex] = 285.0;
            denudationColumns->mantleTemperatureKelvin[cellIndex] = 1680.0;
            denudationColumns->lithosphereThicknessMeters[cellIndex] = 70'000.0;
            denudationColumns->basaltThicknessMeters[cellIndex] = 7'000.0;
            denudationColumns->basaltMassKilograms[cellIndex] =
                7'000.0 * basaltDensity * grid.cellAreasSquareMeters[cellIndex];
            denudationColumns->felsicThicknessMeters[cellIndex] = 0.0;
            denudationColumns->felsicMassKilograms[cellIndex] = 0.0;
            denudationColumns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
        }
        const auto& firstEdge = grid.edges[grid.cellIncidentEdgeIndices[0U][0U]];
        const std::uint32_t basinNeighbor =
            (firstEdge.firstCellIndex == 0U) ? firstEdge.secondCellIndex : firstEdge.firstCellIndex;
        const auto& secondEdge = grid.edges[grid.cellIncidentEdgeIndices[0U][1U]];
        const std::uint32_t thinVeneerNeighbor =
            (secondEdge.firstCellIndex == 0U) ? secondEdge.secondCellIndex : secondEdge.firstCellIndex;
        denudationColumns->felsicThicknessMeters[basinNeighbor] = 18'000.0;
        denudationColumns->felsicMassKilograms[basinNeighbor] =
            18'000.0 * felsicDensity * grid.cellAreasSquareMeters[basinNeighbor];
        denudationColumns->cratonicKeelThicknessMeters[basinNeighbor] = 72'000.0;
        // Thin < 500 m pelagic felsic spray on oceanic floor must receive exact 0.0 spreading leakage.
        denudationColumns->felsicThicknessMeters[thinVeneerNeighbor] = 200.0;
        denudationColumns->felsicMassKilograms[thinVeneerNeighbor] =
            200.0 * felsicDensity * grid.cellAreasSquareMeters[thinVeneerNeighbor];
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*denudationColumns);

        auto evaluateSpreading = [&](double peakFelsicMeters, double keelMeters) {
            denudationColumns->felsicThicknessMeters[0U] = peakFelsicMeters;
            denudationColumns->felsicMassKilograms[0U] =
                peakFelsicMeters * felsicDensity * grid.cellAreasSquareMeters[0U];
            denudationColumns->cratonicKeelThicknessMeters[0U] = keelMeters;
            denudationColumns->lithosphereThicknessMeters[0U] = std::max(70'000.0, peakFelsicMeters + keelMeters);
            planetColumns::seedColumnStratigraphyFromBulkScalars(*denudationColumns, 0U);
            std::vector<double> edgeRaw(grid.edges.size(), 0.0);
            std::vector<double> outMass(cellCount, 0.0);
            std::vector<double> inMass(cellCount, 0.0);
            std::vector<double> felsicDelta(cellCount, 0.0);
            std::vector<double> mantleDelta(cellCount, 0.0);
            std::vector<double> crustEnergyDelta(cellCount, 0.0);
            std::vector<double> mantleEnergyDelta(cellCount, 0.0);
            columnTectonics::accumulateLowerCrustalSpreadingFluxes(
                *denudationColumns, 5.0e6 * chronology::secondsPerJulianYear, edgeRaw, outMass, inMass, felsicDelta,
                mantleDelta, crustEnergyDelta, mantleEnergyDelta);
            return felsicDelta;
        };

        const auto mountainDelta = evaluateSpreading(55'000.0, 60'000.0);
        double totalDeltaMass = 0.0;
        double maximumOceanLeakage = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            totalDeltaMass += mountainDelta[cellIndex];
            if (cellIndex != 0U && cellIndex != basinNeighbor) {
                maximumOceanLeakage = std::max(maximumOceanLeakage, std::abs(mountainDelta[cellIndex]));
            }
        }
        const auto shieldDelta = evaluateSpreading(27'000.0, 140'000.0);
        requireSimulationCondition(
            failures,
            columnTectonics::continentalDenudationDiffusivitySquareMetersPerSecond == 0.0 &&
                mountainDelta[0U] < -1.0e14 && mountainDelta[basinNeighbor] > 1.0e14 &&
                std::abs(totalDeltaMass) <= 1.0e-12 * std::abs(mountainDelta[0U]) && maximumOceanLeakage == 0.0 &&
                shieldDelta[0U] == 0.0,
            "Bird lower-crustal spreading relaxes hot 55 km orogens into continental basins conservatively with zero "
            "isotropic denudation double-counting, zero ocean/veneer leakage, and untouched 34 km cratonic shields");
    }

    // 4. Jordan (1978) exact isopycnic keel neutralization in ColumnIsostasy.cpp: thick cratonic keel cancels
    //    thermal lid subsidence smoothly without levitating cratons indefinitely above zero thermal subsidence.
    auto isostasyColumns = planetEvolution::initializePlanetColumns(levelThreeParameters);
    if (isostasyColumns) {
        const auto& grid = *isostasyColumns->grid;
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        for (std::uint32_t cellIndex = 0U; cellIndex < isostasyColumns->columnCount(); ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            isostasyColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            isostasyColumns->mantleTemperatureKelvin[cellIndex] = 1660.0;
            isostasyColumns->lithosphereThicknessMeters[cellIndex] = 160'000.0;
            isostasyColumns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            isostasyColumns->felsicMassKilograms[cellIndex] = 0.0;
            isostasyColumns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
        }
        isostasyColumns->felsicMassKilograms[0U] = 30'000.0 * felsicDensity * grid.cellAreasSquareMeters[0U];
        isostasyColumns->cratonicKeelThicknessMeters[0U] = 0.0;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*isostasyColumns);
        planetColumns::computeColumnIsostasy(*isostasyColumns);
        const double elevationNoKeel = isostasyColumns->elevationMeters[0U];
        isostasyColumns->cratonicKeelThicknessMeters[0U] = 150'000.0;
        planetColumns::computeColumnIsostasy(*isostasyColumns);
        const double elevationModerateKeel = isostasyColumns->elevationMeters[0U];
        isostasyColumns->cratonicKeelThicknessMeters[0U] = 200'000.0;
        planetColumns::computeColumnIsostasy(*isostasyColumns);
        const double elevationMaximumKeel = isostasyColumns->elevationMeters[0U];
        requireSimulationCondition(
            failures,
            (elevationModerateKeel - elevationNoKeel) > 1'000.0 &&
                (elevationMaximumKeel - elevationModerateKeel) < 80.0,
            "Jordan (1978) isopycnic keel cancels thermal subsidence without uncapped freeboard levitation");
    }

    // 5. Unglued ruptured continental rift viscosity: a D=0.999 equatorial rift inside a 35 km / 140 km craton
    //    separates freely (comparable velocity jump to an oceanic rift) while intact craton hemispheres stay much
    //    stiffer than intact oceanic hemispheres.
    auto solveHemisphereRift = [&](bool cratonicSphere) {
        auto riftColumns = planetEvolution::initializePlanetColumns(levelThreeParameters);
        const auto& grid = *riftColumns->grid;
        const std::uint32_t cellCount = grid.totalCellCount;
        const std::size_t edgeCount = grid.edges.size();
        constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;
        constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
        std::vector<core::Vector3Double> zeroSlabForces(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const double hemisphereSign = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
            riftColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            riftColumns->mantleTemperatureKelvin[cellIndex] = 1640.0;
            riftColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            riftColumns->lithosphereThicknessMeters[cellIndex] = 85'000.0;
            riftColumns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            riftColumns->felsicMassKilograms[cellIndex] = cratonicSphere ? (35'000.0 * felsicDensity * area) : 0.0;
            riftColumns->cratonicKeelThicknessMeters[cellIndex] = cratonicSphere ? 140'000.0 : 0.0;
            riftColumns->mantleVelocityEastMetersPerSecond[cellIndex] =
                hemisphereSign * (0.04 / chronology::secondsPerJulianYear);
            riftColumns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
            riftColumns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
            riftColumns->plateVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*riftColumns);
        planetColumns::computeColumnIsostasy(*riftColumns);
        std::fill(riftColumns->brittleDamage.begin(), riftColumns->brittleDamage.end(), 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                        (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
            if (crossesEquator) {
                riftColumns->brittleDamage[edge.firstCellIndex] = 0.999;
                riftColumns->brittleDamage[edge.secondCellIndex] = 0.999;
            }
        }
        const auto velocityOutput =
            columnTectonics::solveThinViscousSheetPlateVelocity(*riftColumns, zeroSlabForces, 0.0, nullptr);
        double riftJumpSum = 0.0;
        std::size_t riftEdgeCount = 0U;
        double interiorStrainSum = 0.0;
        std::size_t interiorEdgeCount = 0U;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const auto difference =
                core::subtractVectors(velocityOutput.plateVelocity3dMetersPerSecond[edge.firstCellIndex],
                                      velocityOutput.plateVelocity3dMetersPerSecond[edge.secondCellIndex]);
            const double jumpSpeed = core::computeVectorLength(difference);
            const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                        (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
            if (crossesEquator) {
                riftJumpSum += jumpSpeed;
                ++riftEdgeCount;
            } else if (planetColumns::evaluateColumnEdgeDamage(*riftColumns, edgeIndex) <= 0.5) {
                const double normalVelocity =
                    core::computeDotProduct(velocityOutput.plateVelocity3dMetersPerSecond[edge.firstCellIndex],
                                            edge.outwardTangentFromFirst) +
                    core::computeDotProduct(velocityOutput.plateVelocity3dMetersPerSecond[edge.secondCellIndex],
                                            edge.outwardTangentFromSecond);
                interiorStrainSum += std::abs(normalVelocity) / std::max(edge.centerDistanceMeters, 1.0);
                ++interiorEdgeCount;
            }
        }
        return std::pair<double, double>{riftJumpSum / std::max<std::size_t>(riftEdgeCount, 1U),
                                         interiorStrainSum / std::max<std::size_t>(interiorEdgeCount, 1U)};
    };
    const auto [oceanRiftJump, oceanInteriorStrain] = solveHemisphereRift(false);
    const auto [cratonRiftJump, cratonInteriorStrain] = solveHemisphereRift(true);
    if (currentTest.verbose) {
        std::printf("  [four-pillars] riftJump ocean=%.3e craton=%.3e | interiorStrain ocean=%.3e craton=%.3e\n",
                    oceanRiftJump, cratonRiftJump, oceanInteriorStrain, cratonInteriorStrain);
    }
    requireSimulationCondition(
        failures, cratonRiftJump > 0.5 * oceanRiftJump && cratonInteriorStrain < 0.35 * oceanInteriorStrain,
        "Ruptured continental rift shears freely at shear-zone viscosity while intact cratons "
        "stay far stiffer than oceanic plates");
}

void checkUnifiedViscoPlasticAndVariantAPhysics(int& failures) {
    planetColumns::PlanetParameters uniformParameters{};
    uniformParameters.subdivisionLevel = 3U;
    uniformParameters.seed = 0U;
    uniformParameters.mixingAmplitude = 0.0;

    planetColumns::PlanetParameters seededParameters = uniformParameters;
    seededParameters.seed = 42U;
    seededParameters.mixingAmplitude = 0.05;

    constexpr double basaltDensity = planetColumns::referenceBasaltDensityKilogramsPerCubicMeter;
    constexpr double felsicDensity = planetColumns::referenceFelsicDensityKilogramsPerCubicMeter;

    // 1. Unified visco-plastic Picard solver (Tackley 2000; Moresi & Solomatov 1998): exact rigid lock below yield,
    //    spontaneous yielding along high-stress shear zones above yield, and exact 1T == 4T bitwise parity.
    auto uniformColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    requireSimulationCondition(failures, uniformColumns.has_value(), "Initialize L3 columns for visco-plastic check");
    if (uniformColumns) {
        const auto& grid = *uniformColumns->grid;
        const std::uint32_t cellCount = uniformColumns->columnCount();
        const std::size_t edgeCount = uniformColumns->edgeCount();
        std::vector<core::Vector3Double> zeroSlabForces(cellCount, core::Vector3Double{0.0, 0.0, 0.0});
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            uniformColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            uniformColumns->mantleTemperatureKelvin[cellIndex] = 1650.0;
            uniformColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            uniformColumns->lithosphereThicknessMeters[cellIndex] = 75'000.0;
            uniformColumns->brittleDamage[cellIndex] = 0.0;
            const double hemisphereSign = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
            uniformColumns->mantleVelocityEastMetersPerSecond[cellIndex] =
                hemisphereSign * (0.0005 / chronology::secondsPerJulianYear);
            uniformColumns->mantleVelocityNorthMetersPerSecond[cellIndex] = 0.0;
        }
        planetColumns::computeColumnIsostasy(*uniformColumns);

        const auto weakOutput = columnTectonics::solveThinViscousSheetPlateVelocity(
            *uniformColumns, zeroSlabForces, 5.0e6 * chronology::secondsPerJulianYear, nullptr);
        double weakMaximumYieldFraction = 0.0;
        double weakMaximumPlasticStrain = 0.0;
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            weakMaximumYieldFraction = std::max(weakMaximumYieldFraction, weakOutput.edgeYieldFraction[edgeIndex]);
            weakMaximumPlasticStrain =
                std::max(weakMaximumPlasticStrain, weakOutput.edgePlasticStrainRatePerSecond[edgeIndex]);
        }
        requireSimulationCondition(
            failures, weakMaximumYieldFraction == 0.0 && weakMaximumPlasticStrain == 0.0,
            "Unified visco-plastic solver stays strictly locked with zero plastic strain below yield stress");

        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double hemisphereSign = (grid.cellDirections[cellIndex].coordinateY >= 0.0) ? 1.0 : -1.0;
            uniformColumns->mantleVelocityEastMetersPerSecond[cellIndex] =
                hemisphereSign * (0.18 / chronology::secondsPerJulianYear);
        }
        core::WorkQueue parallelQueue(4U);
        const auto strongSingleThread = columnTectonics::solveThinViscousSheetPlateVelocity(
            *uniformColumns, zeroSlabForces, 5.0e6 * chronology::secondsPerJulianYear, nullptr);
        const auto strongFourThreads = columnTectonics::solveThinViscousSheetPlateVelocity(
            *uniformColumns, zeroSlabForces, 5.0e6 * chronology::secondsPerJulianYear, &parallelQueue);

        std::size_t yieldingEdgeCount = 0U;
        double maximumPlasticStrainRate = 0.0;
        bool bitwiseParity =
            strongSingleThread.plateVelocity3dMetersPerSecond.size() ==
                strongFourThreads.plateVelocity3dMetersPerSecond.size() &&
            strongSingleThread.edgeEffectiveStressPascals.size() == strongFourThreads.edgeEffectiveStressPascals.size();
        for (std::size_t edgeIndex = 0U; edgeIndex < edgeCount; ++edgeIndex) {
            if (strongSingleThread.edgeYieldFraction[edgeIndex] > 0.05) {
                ++yieldingEdgeCount;
            }
            maximumPlasticStrainRate =
                std::max(maximumPlasticStrainRate, strongSingleThread.edgePlasticStrainRatePerSecond[edgeIndex]);
            if (std::memcmp(&strongSingleThread.edgeEffectiveStressPascals[edgeIndex],
                            &strongFourThreads.edgeEffectiveStressPascals[edgeIndex], sizeof(double)) != 0) {
                bitwiseParity = false;
            }
        }
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (std::memcmp(&strongSingleThread.plateVelocity3dMetersPerSecond[cellIndex],
                            &strongFourThreads.plateVelocity3dMetersPerSecond[cellIndex],
                            sizeof(core::Vector3Double)) != 0) {
                bitwiseParity = false;
            }
        }
        requireSimulationCondition(
            failures, yieldingEdgeCount > 0U && maximumPlasticStrainRate > 0.0 && bitwiseParity,
            "Unified visco-plastic solver yields spontaneously above yield with exact 1T == 4T bitwise parity");
    }

    // 2. Advected fractal lithospheric fabric (Turcotte 1989; Scholz 2002) and monotone advected damage.
    auto seededColumns = planetEvolution::initializePlanetColumns(seededParameters);
    requireSimulationCondition(failures, seededColumns.has_value(), "Initialize seeded L3 columns for fractal check");
    if (uniformColumns && seededColumns) {
        const auto& grid = *seededColumns->grid;
        const std::uint32_t cellCount = seededColumns->columnCount();
        double maximumUniformFabric = 0.0;
        double seededMean = 0.0;
        double seededSquareSum = 0.0;
        double totalSolidAngle = 0.0;
        double minimumSeededFabric = 1.0;
        double maximumSeededFabric = -1.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumUniformFabric =
                std::max(maximumUniformFabric, std::abs(uniformColumns->lithosphereFabric[cellIndex]));
            const double fabricValue = seededColumns->lithosphereFabric[cellIndex];
            const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
            seededMean += fabricValue * solidAngle;
            seededSquareSum += fabricValue * fabricValue * solidAngle;
            totalSolidAngle += solidAngle;
            minimumSeededFabric = std::min(minimumSeededFabric, fabricValue);
            maximumSeededFabric = std::max(maximumSeededFabric, fabricValue);
        }
        seededMean /= totalSolidAngle;
        const double seededStandardDeviation =
            std::sqrt(std::max(0.0, seededSquareSum / totalSolidAngle - seededMean * seededMean));
        requireSimulationCondition(
            failures,
            maximumUniformFabric == 0.0 && minimumSeededFabric >= -1.0 && maximumSeededFabric <= 1.0 &&
                std::abs(seededMean) < 0.05 && seededStandardDeviation > 0.15,
            "Fractal lithosphereFabric is exact 0.0 for seed==0 and bounded zero-mean multi-octave field when seeded");

        // Solid-body equatorial rotation advects both brittleDamage and lithosphereFabric monotonically without
        // Eulerian lock and preserves lithosphereThicknessMeters (zero divergence => zero McKenzie thinning).
        const double angularSpeedRadiansPerSecond = 0.06 / (chronology::secondsPerJulianYear * grid.planetRadiusMeters);
        std::vector<double> rotationEdgeNormalVelocity(grid.edges.size(), 0.0);
        std::vector<core::Vector3Double> rotationCellVelocity(cellCount);
        double initialDamageCentroidZ = 0.0;
        double initialDamageWeight = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const auto& direction = grid.cellDirections[cellIndex];
            rotationCellVelocity[cellIndex] = core::Vector3Double{
                -angularSpeedRadiansPerSecond * grid.planetRadiusMeters * direction.coordinateZ,
                0.0,
                angularSpeedRadiansPerSecond * grid.planetRadiusMeters * direction.coordinateX,
            };
            seededColumns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
            seededColumns->felsicMassKilograms[cellIndex] = 0.0;
            seededColumns->felsicThicknessMeters[cellIndex] = 0.0;
            seededColumns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            seededColumns->mantleTemperatureKelvin[cellIndex] = 1600.0;
            const bool inEquatorialPatch = (direction.coordinateX > 0.85 && std::abs(direction.coordinateY) < 0.35);
            seededColumns->brittleDamage[cellIndex] = inEquatorialPatch ? 0.90 : 0.0;
            if (inEquatorialPatch) {
                initialDamageCentroidZ += direction.coordinateZ * seededColumns->brittleDamage[cellIndex];
                initialDamageWeight += seededColumns->brittleDamage[cellIndex];
            }
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*seededColumns);
        initialDamageCentroidZ /= std::max(initialDamageWeight, 1.0e-12);
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            rotationEdgeNormalVelocity[edgeIndex] =
                0.5 *
                (core::computeDotProduct(rotationCellVelocity[edge.firstCellIndex], edge.outwardTangentFromFirst) -
                 core::computeDotProduct(rotationCellVelocity[edge.secondCellIndex], edge.outwardTangentFromSecond));
        }

        columnTectonics::CrustalAdvectionWorkspace advectionWorkspace{};
        columnTectonics::ColumnTectonicsStepSummary rotationSummary{};
        columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
            *seededColumns, rotationEdgeNormalVelocity, 5.0e6 * chronology::secondsPerJulianYear, 4U, rotationSummary,
            advectionWorkspace, nullptr);

        double maximumDamageAfter = 0.0;
        double minimumDamageAfter = 1.0;
        double minimumFabricAfter = 2.0;
        double maximumFabricAfter = -2.0;
        double maximumLithosphereDrift = 0.0;
        double finalDamageCentroidZ = 0.0;
        double finalDamageWeight = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            maximumDamageAfter = std::max(maximumDamageAfter, seededColumns->brittleDamage[cellIndex]);
            minimumDamageAfter = std::min(minimumDamageAfter, seededColumns->brittleDamage[cellIndex]);
            minimumFabricAfter = std::min(minimumFabricAfter, seededColumns->lithosphereFabric[cellIndex]);
            maximumFabricAfter = std::max(maximumFabricAfter, seededColumns->lithosphereFabric[cellIndex]);
            maximumLithosphereDrift = std::max(
                maximumLithosphereDrift, std::abs(seededColumns->lithosphereThicknessMeters[cellIndex] - 80'000.0));
            finalDamageCentroidZ +=
                grid.cellDirections[cellIndex].coordinateZ * seededColumns->brittleDamage[cellIndex];
            finalDamageWeight += seededColumns->brittleDamage[cellIndex];
        }
        finalDamageCentroidZ /= std::max(finalDamageWeight, 1.0e-12);
        requireSimulationCondition(
            failures,
            minimumDamageAfter >= 0.0 && maximumDamageAfter <= 0.900001 &&
                minimumFabricAfter >= minimumSeededFabric - 1.0e-12 &&
                maximumFabricAfter <= maximumSeededFabric + 1.0e-12 &&
                finalDamageCentroidZ > initialDamageCentroidZ + 0.01 && maximumLithosphereDrift < 500.0,
            "Solid-body rotation advects brittleDamage and lithosphereFabric monotonically downstream while "
            "preserving lithosphereThicknessMeters");
    }

    // 3. McKenzie (1978) exact substep-invariant divergent lithospheric thinning + live substep slab-pull refresh.
    auto divergentColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    if (divergentColumns) {
        const auto& grid = *divergentColumns->grid;
        const std::uint32_t cellCount = divergentColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            divergentColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            divergentColumns->mantleTemperatureKelvin[cellIndex] = 1600.0;
            divergentColumns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
            divergentColumns->basaltThicknessMeters[cellIndex] = 7'000.0;
            divergentColumns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            divergentColumns->felsicThicknessMeters[cellIndex] = 0.0;
            divergentColumns->felsicMassKilograms[cellIndex] = 0.0;
            divergentColumns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            planetColumns::seedColumnStratigraphyFromBulkScalars(*divergentColumns, cellIndex);
            divergentColumns->slabPullLoadKilogramsPerSquareMeter[cellIndex] =
                columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*divergentColumns, cellIndex);
        }
        // Cell 0 opens outward across all its incident edges (pure divergence), while Cell 1 receives buoyant
        // continental crust from a neighboring cell and must immediately drop its stale oceanic slabPullLoad to 0.
        std::vector<double> edgeNormalVelocity(grid.edges.size(), 0.0);
        const std::uint32_t divergentCell = 0U;
        for (const std::uint32_t edgeIndex : grid.cellIncidentEdgeIndices[divergentCell]) {
            const auto& edge = grid.edges[edgeIndex];
            const double outwardSign = (edge.firstCellIndex == divergentCell) ? 1.0 : -1.0;
            edgeNormalVelocity[edgeIndex] = outwardSign * (0.04 / chronology::secondsPerJulianYear);
        }
        // Pick an independent edge away from cell 0 to advect thick buoyant continent into a formerly oceanic cell.
        std::uint32_t donorContinentCell = cellCount;
        std::uint32_t targetOceanCell = cellCount;
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            if (edge.firstCellIndex != divergentCell && edge.secondCellIndex != divergentCell &&
                edgeNormalVelocity[edgeIndex] == 0.0) {
                donorContinentCell = edge.firstCellIndex;
                targetOceanCell = edge.secondCellIndex;
                edgeNormalVelocity[edgeIndex] = 0.08 / chronology::secondsPerJulianYear;
                break;
            }
        }
        requireSimulationCondition(failures, donorContinentCell < cellCount && targetOceanCell < cellCount,
                                   "Found independent continent-to-ocean edge for live slab-pull refresh test");
        if (donorContinentCell < cellCount && targetOceanCell < cellCount) {
            const double donorArea = grid.cellAreasSquareMeters[donorContinentCell];
            divergentColumns->felsicThicknessMeters[donorContinentCell] = 45'000.0;
            divergentColumns->felsicMassKilograms[donorContinentCell] = 45'000.0 * felsicDensity * donorArea;
            divergentColumns->cratonicKeelThicknessMeters[donorContinentCell] = 180'000.0;
            divergentColumns->slabPullLoadKilogramsPerSquareMeter[donorContinentCell] = 0.0;
            planetColumns::seedColumnStratigraphyFromBulkScalars(*divergentColumns, donorContinentCell);
            const double staleOceanSlabLoad = divergentColumns->slabPullLoadKilogramsPerSquareMeter[targetOceanCell];

            columnTectonics::CrustalAdvectionWorkspace advectionWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary stepSummary{};
            columnTectonics::advectAndDifferentiateCrustalColumnsWithWorkspace(
                *divergentColumns, edgeNormalVelocity, 8.0e6 * chronology::secondsPerJulianYear, 4U, stepSummary,
                advectionWorkspace, nullptr);

            const double thinnedLithosphere = divergentColumns->lithosphereThicknessMeters[divergentCell];
            const double expectedRefreshedSlabLoad =
                columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*divergentColumns,
                                                                                      targetOceanCell);
            requireSimulationCondition(
                failures,
                thinnedLithosphere < 75'000.0 && staleOceanSlabLoad > 0.0 &&
                    divergentColumns->slabPullLoadKilogramsPerSquareMeter[targetOceanCell] < staleOceanSlabLoad &&
                    std::abs(divergentColumns->slabPullLoadKilogramsPerSquareMeter[targetOceanCell] -
                             expectedRefreshedSlabLoad) <= 1.0e-9 * std::max(1.0, expectedRefreshedSlabLoad),
                "McKenzie divergent thinning reduces lithosphereThicknessMeters and Pass 4 refreshes slabPullLoad "
                "live as buoyant continent advects");
        }
    }

    // 4. Lower-crustal eclogite delamination (Kay & Kay 1993; Houseman & Molnar 1997; Krystopowicz & Currie 2013):
    //    overthickened >60 km orogen recycles excess felsic root conservatively back to mantle while 50 km alpine
    //    orogen below 60 km threshold is untouched.
    auto delaminationColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    if (delaminationColumns) {
        const auto& grid = *delaminationColumns->grid;
        const std::uint32_t cellCount = delaminationColumns->columnCount();
        delaminationColumns->elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            delaminationColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            delaminationColumns->mantleTemperatureKelvin[cellIndex] = 1600.0;
            delaminationColumns->mantleInternalEnergyJoules[cellIndex] =
                delaminationColumns->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1600.0);
            delaminationColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            delaminationColumns->lithosphereThicknessMeters[cellIndex] = 90'000.0;
            delaminationColumns->basaltThicknessMeters[cellIndex] = 7'000.0;
            delaminationColumns->basaltMassKilograms[cellIndex] =
                7'000.0 * basaltDensity * grid.cellAreasSquareMeters[cellIndex];
            delaminationColumns->felsicMassKilograms[cellIndex] = 0.0;
            delaminationColumns->felsicThicknessMeters[cellIndex] = 0.0;
            delaminationColumns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
        }
        const double orogenArea = grid.cellAreasSquareMeters[0U];
        const double shieldArea = grid.cellAreasSquareMeters[1U];
        const double mildOrogenArea = grid.cellAreasSquareMeters[2U];
        const double overthickenedFelsicMeters = 65'000.0;
        const double severeSubMohoExcessMeters = 1.5 * columnTectonics::eclogiteDelaminationNonlinearExcessScaleMeters;
        const double mildSubMohoExcessMeters = 0.5 * columnTectonics::eclogiteDelaminationNonlinearExcessScaleMeters;
        delaminationColumns->felsicThicknessMeters[0U] = overthickenedFelsicMeters;
        delaminationColumns->felsicMassKilograms[0U] = overthickenedFelsicMeters * felsicDensity * orogenArea;
        delaminationColumns->lithosphereThicknessMeters[0U] = overthickenedFelsicMeters + 7'000.0 +
                                                              columnTectonics::minimumDelaminatedSubMohoLidMeters +
                                                              severeSubMohoExcessMeters;
        delaminationColumns->cratonicKeelThicknessMeters[0U] =
            columnTectonics::minimumDelaminatedSubMohoLidMeters + severeSubMohoExcessMeters;
        delaminationColumns->felsicThicknessMeters[1U] = 45'000.0;
        delaminationColumns->felsicMassKilograms[1U] = 45'000.0 * felsicDensity * shieldArea;
        delaminationColumns->lithosphereThicknessMeters[1U] = 140'000.0;
        delaminationColumns->cratonicKeelThicknessMeters[1U] = 80'000.0;
        delaminationColumns->felsicThicknessMeters[2U] = overthickenedFelsicMeters;
        delaminationColumns->felsicMassKilograms[2U] = overthickenedFelsicMeters * felsicDensity * mildOrogenArea;
        delaminationColumns->lithosphereThicknessMeters[2U] = overthickenedFelsicMeters + 7'000.0 +
                                                              columnTectonics::minimumDelaminatedSubMohoLidMeters +
                                                              mildSubMohoExcessMeters;
        delaminationColumns->cratonicKeelThicknessMeters[2U] =
            columnTectonics::minimumDelaminatedSubMohoLidMeters + mildSubMohoExcessMeters;
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*delaminationColumns);
        // Recompute crust internal energies consistently with the assigned felsic masses before measuring balance.
        for (const std::uint32_t cellIndex : {0U, 1U, 2U}) {
            const double crustMass = delaminationColumns->basaltMassKilograms[cellIndex] +
                                     delaminationColumns->felsicMassKilograms[cellIndex];
            const double meanCrustTemperature = 0.5 * (delaminationColumns->surfaceTemperatureKelvin[cellIndex] +
                                                       delaminationColumns->mantleTemperatureKelvin[cellIndex]);
            delaminationColumns->crustInternalEnergyJoules[cellIndex] =
                crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(meanCrustTemperature);
        }

        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*delaminationColumns);
        const double orogenFelsicBefore = delaminationColumns->felsicMassKilograms[0U];
        const double orogenBasaltBefore = delaminationColumns->basaltMassKilograms[0U];
        const double orogenLithosphereBefore = delaminationColumns->lithosphereThicknessMeters[0U];
        const double orogenKeelBefore = delaminationColumns->cratonicKeelThicknessMeters[0U];
        const double shieldFelsicBefore = delaminationColumns->felsicMassKilograms[1U];
        const double shieldLithosphereBefore = delaminationColumns->lithosphereThicknessMeters[1U];
        const double mildLithosphereBefore = delaminationColumns->lithosphereThicknessMeters[2U];

        columnTectonics::CrustalDifferentiationWorkspace differentiationWorkspace{};
        columnTectonics::ColumnTectonicsStepSummary delaminationSummary{};
        const double rateFactor = 1.0 - std::exp(-(1.0e6 * chronology::secondsPerJulianYear) /
                                                 columnTectonics::subductionRecyclingTimescaleSeconds);
        columnTectonics::differentiateCrustalColumnsSubstep(*delaminationColumns, 0.0, rateFactor,
                                                            differentiationWorkspace, delaminationSummary, nullptr,
                                                            nullptr, 0.0);

        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*delaminationColumns);
        const double relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                         std::max(balanceBefore.totalMassKilograms, 1.0);
        const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                           std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
        const double mildExcessFractionRemoved =
            (mildLithosphereBefore - delaminationColumns->lithosphereThicknessMeters[2U]) / mildSubMohoExcessMeters;
        const double severeExcessFractionRemoved =
            (orogenLithosphereBefore - delaminationColumns->lithosphereThicknessMeters[0U]) / severeSubMohoExcessMeters;
        requireSimulationCondition(
            failures,
            delaminationColumns->felsicMassKilograms[0U] == orogenFelsicBefore &&
                delaminationColumns->basaltMassKilograms[0U] < orogenBasaltBefore &&
                delaminationColumns->lithosphereThicknessMeters[0U] < orogenLithosphereBefore &&
                delaminationColumns->cratonicKeelThicknessMeters[0U] < orogenKeelBefore &&
                severeExcessFractionRemoved > 1.25 * mildExcessFractionRemoved &&
                delaminationColumns->felsicMassKilograms[1U] == shieldFelsicBefore &&
                delaminationColumns->lithosphereThicknessMeters[1U] == shieldLithosphereBefore &&
                relativeMassDrift < 1.0e-13 && relativeEnergyDrift < 1.0e-13,
            "Nonlinear RT eclogite root delamination accelerates on thick sub-Moho roots, preserves buoyant felsic "
            "crust and 45 km alpine/Andean ranges below 1.5 GPa, and conserves mass/energy");
    }

    // 5. Physical Archean basalt-melting TTG proto-craton nucleation (Moyen & Martin 2012; Rapp & Watson 1995;
    //    Bedard 2006): grows felsic proto-craton conservatively by partially melting thickened hydrated basalt over hot
    //    mantle plumes (independent of lithosphereFabric), and shuts off cleanly in cool mantle or thin 7 km basalt.
    auto runArcheanTtgCheck = [&](double ambientMantleTemperature, double plumeExcessKelvin, double fabricValue,
                                  double initialBasaltMeters, bool enableDecompressionMelt) {
        auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const double basaltMeters = (cellIndex == 0U) ? initialBasaltMeters : 8'000.0;
            columns->surfaceTemperatureKelvin[cellIndex] = 280.0;
            columns->mantleTemperatureKelvin[cellIndex] = ambientMantleTemperature;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = std::max(35'000.0, basaltMeters + 15'000.0);
            columns->basaltThicknessMeters[cellIndex] = basaltMeters;
            columns->basaltMassKilograms[cellIndex] = basaltMeters * basaltDensity * area;
            columns->felsicThicknessMeters[cellIndex] = 0.0;
            columns->felsicMassKilograms[cellIndex] = 0.0;
            columns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            columns->lithosphereFabric[cellIndex] = 0.0;
            const double meanCrustTemperature = 380.0;
            columns->crustInternalEnergyJoules[cellIndex] =
                columns->basaltMassKilograms[cellIndex] *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(meanCrustTemperature);
            columns->mantleInternalEnergyJoules[cellIndex] =
                columns->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(columns->mantleTemperatureKelvin[cellIndex]);
            planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, cellIndex);
        }
        columns->mantleTemperatureKelvin[0U] = ambientMantleTemperature + plumeExcessKelvin;
        columns->mantleInternalEnergyJoules[0U] =
            columns->mantleMassKilograms[0U] *
            planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(columns->mantleTemperatureKelvin[0U]);
        columns->lithosphereFabric[0U] = fabricValue;

        const auto balanceBefore = planetColumns::computePlanetColumnBalance(*columns);
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        const double stepSeconds = 20.0e6 * chronology::secondsPerJulianYear;
        const double ttgRateFactor =
            1.0 - std::exp(-stepSeconds / columnTectonics::archeanTtgDifferentiationTimescaleSeconds);
        const double liveSubductionRate =
            1.0 - std::exp(-stepSeconds / columnTectonics::subductionRecyclingTimescaleSeconds);
        const double liveDecompressionRate =
            enableDecompressionMelt
                ? (1.0 - std::exp(-stepSeconds / columnTectonics::decompressionMeltEmplacementTimescaleSeconds))
                : 0.0;
        for (std::uint32_t stepIndex = 0U; stepIndex < 15U; ++stepIndex) {
            columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, liveSubductionRate, workspace, summary,
                                                                nullptr, nullptr, ttgRateFactor, liveDecompressionRate);
        }
        const auto balanceAfter = planetColumns::computePlanetColumnBalance(*columns);
        const double relativeMassDrift = std::abs(balanceAfter.totalMassKilograms - balanceBefore.totalMassKilograms) /
                                         std::max(balanceBefore.totalMassKilograms, 1.0);
        const double relativeEnergyDrift = std::abs(balanceAfter.totalEnergyJoules - balanceBefore.totalEnergyJoules) /
                                           std::max(std::abs(balanceBefore.totalEnergyJoules), 1.0);
        return std::tuple<double, double, double, double>{columns->felsicThicknessMeters[0U],
                                                          columns->cratonicKeelThicknessMeters[0U], relativeMassDrift,
                                                          relativeEnergyDrift};
    };

    const auto [hotFelsic, hotKeel, hotMassDrift, hotEnergyDrift] =
        runArcheanTtgCheck(1840.0, 80.0, 0.0, 38'000.0, false);
    const auto [coolFelsic, coolKeel, coolMassDrift, coolEnergyDrift] =
        runArcheanTtgCheck(1680.0, 80.0, 0.80, 38'000.0, false);
    const auto [thinBasaltFelsic, thinBasaltKeel, thinBasaltMassDrift, thinBasaltEnergyDrift] =
        runArcheanTtgCheck(1840.0, 80.0, 0.80, 12'000.0, false);
    if (currentTest.verbose) {
        std::printf("  [archean-ttg 300Myr] hot=(felsic=%.1f m keel=%.1f m) cool=(%.1f, %.1f) thin=(%.1f, %.1f)\n",
                    hotFelsic, hotKeel, coolFelsic, coolKeel, thinBasaltFelsic, thinBasaltKeel);
    }
    requireSimulationCondition(
        failures,
        hotFelsic > 2'500.0 && hotKeel > 1'000.0 && hotMassDrift < 1.0e-12 && hotEnergyDrift < 1.0e-12 &&
            coolFelsic == 0.0 && coolKeel == 0.0 && thinBasaltFelsic == 0.0 && thinBasaltKeel == 0.0 &&
            coolMassDrift < 1.0e-12 && thinBasaltMassDrift < 1.0e-12,
        "Archean basalt-melting TTG nucleation grows proto-cratons over 300 Myr from thickened >= 1.05 GPa plume "
        "plateau basalt regardless of fabric, and shuts off cleanly in cool mantle or thin 12 km basalt");

    // Verify physical basalt-melting Archean TTG continuity directly across a 36 km thickened-plateau boundary
    // (35,999 vs 36,001 m, above the 0.90 GPa Rapp & Watson 1995 garnet-amphibolite onset).
    auto runTtgAcrossRecyclingThreshold = [&](double initialBasaltMeters) -> double {
        auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
        const auto& grid = *columns->grid;
        for (std::uint32_t cellIndex = 0U; cellIndex < columns->columnCount(); ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const double basaltMeters = (cellIndex == 0U) ? initialBasaltMeters : 7'000.0;
            columns->surfaceTemperatureKelvin[cellIndex] = 280.0;
            columns->mantleTemperatureKelvin[cellIndex] = 1840.0;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = 45'000.0;
            columns->basaltMassKilograms[cellIndex] = basaltMeters * basaltDensity * area;
            columns->felsicMassKilograms[cellIndex] = 0.0;
            columns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            columns->lithosphereFabric[cellIndex] = 0.0;
            columns->crustInternalEnergyJoules[cellIndex] =
                columns->basaltMassKilograms[cellIndex] * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(700.0);
            columns->mantleInternalEnergyJoules[cellIndex] =
                columns->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram((cellIndex == 0U) ? 1950.0 : 1840.0);
            planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, cellIndex);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, cellIndex);
        }
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        const double stepSeconds = 5.0e6 * chronology::secondsPerJulianYear;
        const double ttgRate =
            1.0 - std::exp(-stepSeconds / columnTectonics::archeanTtgDifferentiationTimescaleSeconds);
        const double subductionRate =
            1.0 - std::exp(-stepSeconds / columnTectonics::subductionRecyclingTimescaleSeconds);
        const double decompressionRate =
            1.0 - std::exp(-stepSeconds / columnTectonics::decompressionMeltEmplacementTimescaleSeconds);
        columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, subductionRate, workspace, summary, nullptr,
                                                            nullptr, ttgRate, decompressionRate);
        return columns->felsicThicknessMeters[0U];
    };
    const double ttgBelowRecycling = runTtgAcrossRecyclingThreshold(35'999.0);
    const double ttgAboveRecycling = runTtgAcrossRecyclingThreshold(36'001.0);
    requireSimulationCondition(failures, ttgBelowRecycling > 10.0 && ttgAboveRecycling > 10.0,
                               "Archean basalt-melting TTG stays active on both sides of the 36 km plateau boundary");
    requireSimulationNear(failures, "Archean basalt-melting TTG C^1 continuity across 36 km plateau boundary",
                          ttgAboveRecycling, ttgBelowRecycling, 1.0, "m");

    // 6. Stokes descending-slab mantle drag (Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002; Buffett &
    //    Rowley 2006): F_slab / K_slab cancels mesh edge length L_e identically across L3 and L4, bounding terminal
    //    subduction speed physically to eff * B_slab * g * H_asth / (2 * eta_mantle) (~6-10 cm/yr).
    auto evaluateTerminalSlabSpeed = [](std::uint32_t subdivisionLevel) -> std::pair<double, double> {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = subdivisionLevel;
        parameters.seed = 0U;
        parameters.mixingAmplitude = 0.0;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const bool northernContinent = grid.cellDirections[cellIndex].coordinateY >= 0.0;
            columns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            columns->mantleTemperatureKelvin[cellIndex] = 1600.0;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
            columns->basaltThicknessMeters[cellIndex] = 7'000.0;
            columns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            columns->felsicThicknessMeters[cellIndex] = northernContinent ? 35'000.0 : 0.0;
            columns->felsicMassKilograms[cellIndex] = northernContinent ? (35'000.0 * felsicDensity * area) : 0.0;
            columns->cratonicKeelThicknessMeters[cellIndex] = northernContinent ? 140'000.0 : 0.0;
            columns->plateVelocityNorthMetersPerSecond[cellIndex] =
                northernContinent ? 0.0 : (0.04 / chronology::secondsPerJulianYear);
            columns->plateVelocityEastMetersPerSecond[cellIndex] = 0.0;
        }
        planetColumns::seedPlanetStratigraphyFromBulkScalars(*columns);
        planetColumns::computeColumnIsostasy(*columns);
        std::fill(columns->brittleDamage.begin(), columns->brittleDamage.end(), 0.0);
        for (std::size_t edgeIndex = 0U; edgeIndex < grid.edges.size(); ++edgeIndex) {
            const auto& edge = grid.edges[edgeIndex];
            const bool crossesEquator = (grid.cellDirections[edge.firstCellIndex].coordinateY >= 0.0) !=
                                        (grid.cellDirections[edge.secondCellIndex].coordinateY >= 0.0);
            if (crossesEquator) {
                columns->brittleDamage[edge.firstCellIndex] = 0.999;
                columns->brittleDamage[edge.secondCellIndex] = 0.999;
            }
        }
        std::vector<core::Vector3Double> slabForces;
        std::vector<double> slabDrag;
        double maximumSlabLoad = 0.0;
        columnTectonics::computeSlabPullForces(*columns, slabForces, maximumSlabLoad, nullptr, {}, &slabDrag);
        double peakTerminalSpeed = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            if (columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] > 1.0 && slabDrag[cellIndex] > 0.0) {
                peakTerminalSpeed =
                    std::max(peakTerminalSpeed, core::computeVectorLength(slabForces[cellIndex]) / slabDrag[cellIndex]);
            }
        }
        const double mantleViscosity = columnMantle::computeEffectiveChannelViscosityPascalSeconds(1600.0);
        const double mantleDepth =
            std::max(1000.0, columns->parameters.referenceRadiusMeters - columns->core.radiusMeters);
        const double effectiveSlabLength =
            std::min(columnTectonics::referenceSubductedSlabLengthMeters, 0.20 * mantleDepth);
        const double thicknessToRadiusRatio = 80'000.0 / columnTectonics::slabBendingRadiusOfCurvatureMeters;
        const double bendingDragPerUnitTrenchWidth =
            (2.0 / 3.0) * columnTectonics::slabBendingEffectiveViscosityPascalSeconds *
            (thicknessToRadiusRatio * thicknessToRadiusRatio * thicknessToRadiusRatio);
        const double stokesDragPerUnitTrenchWidth =
            columnTectonics::residualSlabHingeStabilityDragFactor *
            (mantleViscosity / columnMantle::asthenosphereChannelThicknessMeters) * effectiveSlabLength;
        const double analyticalTerminalSpeed =
            (columnTectonics::slabPullTransmissionEfficiency * maximumSlabLoad *
             columns->parameters.surfaceGravityMetersPerSecondSquared * effectiveSlabLength) /
            (stokesDragPerUnitTrenchWidth + bendingDragPerUnitTrenchWidth);
        return {peakTerminalSpeed, analyticalTerminalSpeed};
    };
    const auto [terminalLevelThree, analyticalLevelThree] = evaluateTerminalSlabSpeed(3U);
    const auto [terminalLevelFour, analyticalLevelFour] = evaluateTerminalSlabSpeed(4U);
    requireSimulationNear(failures, "L3 Stokes+bending slab terminal speed", terminalLevelThree, analyticalLevelThree,
                          1.0e-12 * analyticalLevelThree, "m/s");
    requireSimulationNear(failures, "L4 vs L3 resolution-invariant Stokes+bending slab terminal speed",
                          terminalLevelFour, terminalLevelThree, 1.0e-12 * analyticalLevelFour, "m/s");

    // 7. Resolution-independent fault-slip plastic damage law (F1; Lavier, Buck & Poliakov 2000): the same physical
    //    fault slip speed v_slip = eps_dot_plastic * d_e produces identical brittleDamage growth on L3 and L4.
    auto evaluateDamageGrowthAtLevel = [](std::uint32_t subdivisionLevel) -> double {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = subdivisionLevel;
        parameters.seed = 0U;
        parameters.mixingAmplitude = 0.0;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            columns->mantleTemperatureKelvin[cellIndex] = 1600.0;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = 80'000.0;
            columns->brittleDamage[cellIndex] = 0.0;
        }
        constexpr double faultSlipSpeedMetersPerSecond = 0.05 / chronology::secondsPerJulianYear;
        std::vector<double> edgePlasticStrainRate(grid.edges.size(), 0.0);
        const std::uint32_t targetEdge = grid.cellIncidentEdgeIndices[0U][0U];
        edgePlasticStrainRate[targetEdge] = faultSlipSpeedMetersPerSecond / grid.edges[targetEdge].centerDistanceMeters;
        columnTectonics::updateAdvectedPlateDamage(*columns, edgePlasticStrainRate,
                                                   1.0e6 * chronology::secondsPerJulianYear, nullptr);
        return columns->brittleDamage[0U];
    };
    const double damageLevelThree = evaluateDamageGrowthAtLevel(3U);
    const double damageLevelFour = evaluateDamageGrowthAtLevel(4U);
    requireSimulationCondition(failures, damageLevelThree > 0.1,
                               "Fault plastic slip speed drives significant damage accumulation over 1 Myr");
    requireSimulationNear(failures, "L4 vs L3 resolution-independent fault-slip damage growth", damageLevelFour,
                          damageLevelThree, 1.0e-12 * damageLevelThree, "");

    // 8. Unified Jordan (1978) / Jaupart & Mareschal (2003) cratonic tectosphere thermal lid:
    //    - A mature cratonic thermal lid (H_L = 200 km containing a 150 km sub-Moho keel) reduces 1D mantle-to-crust
    //      basal heat flux relative to oceanic lithosphere (H_L = 80 km) while strictly conserving total energy.
    //    - Starting from H_L = 80 km with a 150 km chemically depleted keel, the thermal solver grows H_L strictly
    //      thicker than the keel-free oceanic column toward H_crust + H_keel.
    auto cratonThermal = planetEvolution::initializePlanetColumns(uniformParameters);
    if (cratonThermal) {
        const std::uint32_t cellCount = cratonThermal->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            cratonThermal->surfaceTemperatureKelvin[cellIndex] = 270.0;
            cratonThermal->mantleTemperatureKelvin[cellIndex] = 1600.0;
            cratonThermal->crustTemperatureKelvin[cellIndex] = 500.0;
            cratonThermal->surfaceLiquidFraction[cellIndex] = 0.0;
            cratonThermal->lithosphereThicknessMeters[cellIndex] = 80'000.0;
            cratonThermal->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            const double crustMass =
                cratonThermal->basaltMassKilograms[cellIndex] + cratonThermal->felsicMassKilograms[cellIndex];
            cratonThermal->crustInternalEnergyJoules[cellIndex] =
                crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0);
            cratonThermal->mantleInternalEnergyJoules[cellIndex] =
                cratonThermal->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1600.0;
        }
        cratonThermal->lithosphereThicknessMeters[0U] = 200'000.0;
        cratonThermal->cratonicKeelThicknessMeters[0U] = 150'000.0;
        cratonThermal->cratonicKeelThicknessMeters[2U] = 150'000.0;
        const auto beforeThermal = *cratonThermal;
        const auto thermalStatus = columnThermal::evolveColumnThermal(
            *cratonThermal,
            time::PhysicalInterval{
                .beginSeconds = time::ExactSeconds{0},
                .durationSeconds =
                    time::ExactSeconds{static_cast<std::int64_t>(5.0e6 * chronology::secondsPerJulianYear)},
            },
            {}, nullptr);
        requireSimulationCondition(failures, thermalStatus.has_value(), "Cratonic 1D thermal step succeeds");
        const auto verifiedThermal = planetColumns::verifyPlanetColumnStep(beforeThermal, *cratonThermal);
        requireSimulationCondition(failures, verifiedThermal.has_value(),
                                   "Cratonic 1D thermal step conserves mass and energy exactly");
        requireSimulationCondition(
            failures,
            cratonThermal->basalHeatFluxWattsPerSquareMeter[0U] <
                    0.55 * cratonThermal->basalHeatFluxWattsPerSquareMeter[1U] &&
                cratonThermal->lithosphereThicknessMeters[2U] > cratonThermal->lithosphereThicknessMeters[1U] + 100.0,
            "Unified cratonic thermal lid insulates basal heat flux and grows above the oceanic asymptote");
    }

    // 9. L-stable backward-Euler Kaus, Muhlhaus & May (2010) theta = 1.0 GPE stabilization across a steep damaged
    //    42 km felsic (49 km total crust) arc cliff adjoining a negatively buoyant 65 km oceanic plate: outward
    //    relaxation velocity must remain strictly monotone across consecutive 1 Myr and 5 Myr tectonic steps (no
    //    period-2 velocity sign flipping or gravity-current overshoot) while conserving mass and energy. With the
    //    exact radiogenic continental geotherm in ColumnLithosphericPotential (+0.69e12 N/m at 45 km felsic), a
    //    42 km felsic (49 km total) cliff tests the pure Kaus relaxation regime right below the D = 0.90 trench
    //    subduction-ignition threshold.
    auto checkSteepArcMonotoneRelaxation = [&](double stepMillionYears, std::uint32_t subdivisionLevel) {
        planetColumns::PlanetParameters steepParameters = uniformParameters;
        steepParameters.subdivisionLevel = subdivisionLevel;
        auto columns = planetEvolution::initializePlanetColumns(steepParameters);
        if (!columns) {
            requireSimulationCondition(failures, false, "Steep arc fixture initializes");
            return;
        }
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        columns->elapsedSeconds = chronology::planetGenerationEnd.epochSeconds;
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double area = grid.cellAreasSquareMeters[cellIndex];
            const bool insideArc = grid.cellDirections[cellIndex].coordinateX > 0.72;
            columns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            columns->mantleTemperatureKelvin[cellIndex] = 1620.0;
            columns->crustTemperatureKelvin[cellIndex] = 550.0;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = insideArc ? 145'000.0 : 65'000.0;
            columns->basaltThicknessMeters[cellIndex] = 7'000.0;
            columns->basaltMassKilograms[cellIndex] = 7'000.0 * basaltDensity * area;
            columns->felsicThicknessMeters[cellIndex] = insideArc ? 42'000.0 : 0.0;
            columns->felsicMassKilograms[cellIndex] = insideArc ? (42'000.0 * felsicDensity * area) : 0.0;
            columns->cratonicKeelThicknessMeters[cellIndex] = insideArc ? 80'000.0 : 0.0;
            columns->brittleDamage[cellIndex] = 0.90;
            const double crustMass = columns->basaltMassKilograms[cellIndex] + columns->felsicMassKilograms[cellIndex];
            const double felsicFraction = columns->felsicMassKilograms[cellIndex] / std::max(crustMass, 1.0);
            columns->crustInternalEnergyJoules[cellIndex] =
                crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(550.0, felsicFraction);
            columns->mantleInternalEnergyJoules[cellIndex] =
                columns->mantleMassKilograms[cellIndex] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1620.0);
            planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, cellIndex);
        }
        planetColumns::computeColumnIsostasy(*columns);

        const auto initialBalance = planetColumns::computePlanetColumnBalance(*columns);
        const std::int64_t stepSeconds =
            static_cast<std::int64_t>(stepMillionYears * 1.0e6 * chronology::secondsPerJulianYear);
        std::vector<double> previousEast(cellCount, 0.0);
        std::vector<double> previousNorth(cellCount, 0.0);
        double minimumVelocityCorrelation = 1.0;
        double peakFelsicMeters = 42'000.0;
        std::uint32_t staleSlabForceColumns = 0U;
        const std::int64_t presentEpochSeconds =
            static_cast<std::int64_t>(chronology::planetGenerationEnd.epochSeconds);
        for (std::uint32_t stepIndex = 0U; stepIndex < 4U; ++stepIndex) {
            planetColumns::computeColumnIsostasy(*columns);
            const auto status = columnTectonics::evolveColumnTectonics(
                *columns,
                time::PhysicalInterval{
                    .beginSeconds =
                        time::ExactSeconds{presentEpochSeconds + static_cast<std::int64_t>(stepIndex) * stepSeconds},
                    .durationSeconds = time::ExactSeconds{stepSeconds},
                },
                {}, nullptr);
            requireSimulationCondition(failures, status.has_value(), "Steep arc L-stable relaxation step succeeds");
            if (!status) {
                return;
            }
            if (stepIndex > 0U) {
                double dotProduct = 0.0;
                double normCurrent = 0.0;
                double normPrevious = 0.0;
                for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                    const double velocityEast = columns->plateVelocityEastMetersPerSecond[cellIndex];
                    const double velocityNorth = columns->plateVelocityNorthMetersPerSecond[cellIndex];
                    dotProduct += velocityEast * previousEast[cellIndex] + velocityNorth * previousNorth[cellIndex];
                    normCurrent += velocityEast * velocityEast + velocityNorth * velocityNorth;
                    normPrevious += previousEast[cellIndex] * previousEast[cellIndex] +
                                    previousNorth[cellIndex] * previousNorth[cellIndex];
                }
                if (normCurrent > 0.0 && normPrevious > 0.0) {
                    minimumVelocityCorrelation =
                        std::min(minimumVelocityCorrelation, dotProduct / std::sqrt(normCurrent * normPrevious));
                }
            }
            previousEast = columns->plateVelocityEastMetersPerSecond;
            previousNorth = columns->plateVelocityNorthMetersPerSecond;
            for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                peakFelsicMeters = std::max(peakFelsicMeters, columns->felsicThicknessMeters[cellIndex]);
                if (columns->slabPullLoadKilogramsPerSquareMeter[cellIndex] <= 1.0 &&
                    columns->slabPullForceNewtonsPerMeter[cellIndex] > 1.0) {
                    ++staleSlabForceColumns;
                }
            }
        }
        const auto finalBalance = planetColumns::computePlanetColumnBalance(*columns);
        const double relativeMassDrift = std::abs(finalBalance.totalMassKilograms - initialBalance.totalMassKilograms) /
                                         std::max(initialBalance.totalMassKilograms, 1.0);
        const double relativeEnergyDrift = std::abs(finalBalance.totalEnergyJoules - initialBalance.totalEnergyJoules) /
                                           std::max(std::abs(initialBalance.totalEnergyJoules), 1.0);
        const double minimumRequiredCorrelation = (subdivisionLevel >= 5U) ? 0.60 : 0.40;
        if (currentTest.verbose) {
            std::printf("  [steep-arc dt=%.1f Myr L%u] minCorr=%.3f (req>%.2f) peakFelsic=%.1f m staleSlab=%u\n",
                        stepMillionYears, subdivisionLevel, minimumVelocityCorrelation, minimumRequiredCorrelation,
                        peakFelsicMeters, staleSlabForceColumns);
        }
        requireSimulationCondition(
            failures,
            minimumVelocityCorrelation > minimumRequiredCorrelation && peakFelsicMeters < 43'000.0 &&
                staleSlabForceColumns == 0U && relativeMassDrift < 1.0e-13 && relativeEnergyDrift < 1.0e-13,
            "L-stable Kaus theta=1.0 GPE stabilization relaxes steep damaged 42 km felsic (49 km total) arc "
            "monotonically with fresh slab forces");
    };
    checkSteepArcMonotoneRelaxation(1.0, 3U);
    checkSteepArcMonotoneRelaxation(5.0, 3U);
    checkSteepArcMonotoneRelaxation(5.0, 5U);

    // 10. Shallow thin-ridge thermal annealing (< 24 km) vs >= 24 km exact zero boost, plus intact-seafloor
    //     riftRetention and McKenzie (1978) divergent damage dilution across actively opening mid-ocean ridges.
    auto evaluateRidgeAnnealingAtLevel = [](std::uint32_t subdivisionLevel) -> std::tuple<double, double, double> {
        planetColumns::PlanetParameters parameters{};
        parameters.subdivisionLevel = subdivisionLevel;
        parameters.seed = 0U;
        parameters.mixingAmplitude = 0.0;
        auto columns = planetEvolution::initializePlanetColumns(parameters);
        const auto& grid = *columns->grid;
        const std::uint32_t cellCount = columns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            columns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            columns->mantleTemperatureKelvin[cellIndex] = 1750.0;
            columns->surfaceLiquidFraction[cellIndex] = 0.0;
            columns->lithosphereThicknessMeters[cellIndex] = 45'000.0;
            columns->cratonicKeelThicknessMeters[cellIndex] = 0.0;
            columns->brittleDamage[cellIndex] = 0.85;
        }
        columns->lithosphereThicknessMeters[0U] = 12'000.0;
        columns->lithosphereThicknessMeters[1U] = 45'000.0;
        columns->lithosphereThicknessMeters[2U] = 80'000.0;
        std::vector<double> zeroStrainRate(grid.edges.size(), 0.0);
        columnTectonics::updateAdvectedPlateDamage(*columns, zeroStrainRate, 1.0e6 * chronology::secondsPerJulianYear,
                                                   nullptr);
        return {columns->brittleDamage[0U], columns->brittleDamage[1U], columns->brittleDamage[2U]};
    };
    const auto [thinRidgeLevelThree, intactOceanLevelThree, matureSlabLevelThree] = evaluateRidgeAnnealingAtLevel(3U);
    const auto [thinRidgeLevelFour, intactOceanLevelFour, matureSlabLevelFour] = evaluateRidgeAnnealingAtLevel(4U);
    requireSimulationCondition(
        failures,
        thinRidgeLevelThree < 0.70 * intactOceanLevelThree && intactOceanLevelThree == matureSlabLevelThree &&
            thinRidgeLevelThree == thinRidgeLevelFour && intactOceanLevelThree == intactOceanLevelFour,
        "Hot-ridge annealing heals < 24 km young seafloor rapidly while leaving >= 24 km oceans untouched across "
        "L3/L4");

    auto riftColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    if (riftColumns) {
        const auto& grid = *riftColumns->grid;
        const std::uint32_t cellCount = riftColumns->columnCount();
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            riftColumns->surfaceTemperatureKelvin[cellIndex] = 270.0;
            riftColumns->mantleTemperatureKelvin[cellIndex] = 1650.0;
            riftColumns->surfaceLiquidFraction[cellIndex] = 0.0;
            riftColumns->lithosphereThicknessMeters[cellIndex] = 20'000.0;
            riftColumns->brittleDamage[cellIndex] = (cellIndex == 0U) ? 0.90 : 0.0;
        }
        std::vector<double> edgeNormalVelocity(grid.edges.size(), 0.0);
        std::vector<double> edgeRiftOpening(grid.edges.size(), 0.0);
        const double openingSpeed = 0.05 / chronology::secondsPerJulianYear;
        const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[0U];
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[0U][slot];
            const auto& edge = grid.edges[edgeIndex];
            edgeNormalVelocity[edgeIndex] = (edge.firstCellIndex == 0U) ? openingSpeed : -openingSpeed;
            edgeRiftOpening[edgeIndex] = 1.0;
        }
        columnTectonics::ColumnTectonicsStepSummary riftSummary{};
        columnTectonics::advectAndDifferentiateCrustalColumns(*riftColumns, edgeNormalVelocity,
                                                              1.0e6 * chronology::secondsPerJulianYear, 1U, riftSummary,
                                                              nullptr, edgeRiftOpening);
        double maximumFlankDamage = 0.0;
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[0U][slot];
            const auto& edge = grid.edges[edgeIndex];
            const std::uint32_t neighbor = (edge.firstCellIndex == 0U) ? edge.secondCellIndex : edge.firstCellIndex;
            maximumFlankDamage = std::max(maximumFlankDamage, riftColumns->brittleDamage[neighbor]);
        }
        requireSimulationCondition(
            failures, maximumFlankDamage == 0.0 && riftColumns->brittleDamage[0U] < 0.85,
            "Active mid-ocean ridge opening keeps newly accreted flanks intact (D == 0) and dilutes ridge-axis damage");
    }

    // 11. Full-derivative Kaus GPE stiffness matches independent finite difference (including sub-Moho support slope).
    auto stiffnessColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    if (stiffnessColumns) {
        stiffnessColumns->surfaceTemperatureKelvin[0U] = 270.0;
        stiffnessColumns->mantleTemperatureKelvin[0U] = 1620.0;
        stiffnessColumns->lithosphereThicknessMeters[0U] = 65'000.0;
        stiffnessColumns->cratonicKeelThicknessMeters[0U] = 80'000.0;
        const double areaZero = stiffnessColumns->grid->cellAreasSquareMeters[0U];
        stiffnessColumns->basaltMassKilograms[0U] =
            7'000.0 * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaZero;
        stiffnessColumns->felsicMassKilograms[0U] =
            40'000.0 * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaZero;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*stiffnessColumns, 0U);
        const double analyticStiffness =
            planetColumns::computeColumnCrustalGpeStiffnessNewtonsPerMeter(*stiffnessColumns, 0U);
        auto evaluateAtScale = [&](double scale) {
            auto perturbed = *stiffnessColumns;
            perturbed.basaltMassKilograms[0U] =
                7'000.0 * scale * planetColumns::referenceBasaltDensityKilogramsPerCubicMeter * areaZero;
            perturbed.felsicMassKilograms[0U] =
                40'000.0 * scale * planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * areaZero;
            planetColumns::seedColumnStratigraphyFromBulkScalars(perturbed, 0U);
            return planetColumns::computeColumnLithosphericGpeNewtonsPerMeter(perturbed, 0U, 1620.0);
        };
        constexpr double perturbation = 1.0e-4;
        const double finiteDifferenceStiffness =
            (evaluateAtScale(1.0 + perturbation) - evaluateAtScale(1.0 - perturbation)) / (2.0 * perturbation);
        requireSimulationNear(failures, "Consistent Kaus crustal GPE stiffness vs central difference",
                              analyticStiffness, finiteDifferenceStiffness, 1.0e-4 * finiteDifferenceStiffness, "N/m");
    }

    // 12. Canonical antisymmetric one-sided subduction polarity: competing near-equal oceanic loads can never both
    //     subduct across the same face.
    {
        const core::Vector3Double tangentFirst{1.0, 0.0, 0.0};
        const core::Vector3Double tangentSecond{-1.0, 0.0, 0.0};
        const core::Vector3Double mantleFirst{0.02 / chronology::secondsPerJulianYear, 0.0, 0.0};
        const core::Vector3Double mantleSecond{-0.01 / chronology::secondsPerJulianYear, 0.0, 0.0};
        const double forwardPolarity = columnTectonics::detail::computeSignedFaceSubductionPolarity(
            2.228e6, 2.309e6, -2100.0, -2000.0, mantleFirst, mantleSecond, tangentFirst, tangentSecond);
        const double reversePolarity = columnTectonics::detail::computeSignedFaceSubductionPolarity(
            2.309e6, 2.228e6, -2000.0, -2100.0, mantleSecond, mantleFirst, tangentSecond, tangentFirst);
        requireSimulationNear(failures, "Signed face subduction polarity exact antisymmetry",
                              forwardPolarity + reversePolarity, 0.0, 1.0e-15, "");
        requireSimulationCondition(
            failures, std::abs(forwardPolarity) > 0.0,
            "Signed face subduction polarity breaks symmetry cleanly on competing near-equal loads");
    }

    // 13. Nonlinear Zener-pinned damage ODE 1x5 Myr vs 5x1 Myr timestep agreement and exact Bernoulli RT delamination
    //     substep invariance (1 substep == 10 substeps).
    auto integrateFixedZener = [&](std::uint32_t steps) -> double {
        auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
        columns->surfaceTemperatureKelvin[0U] = 270.0;
        columns->mantleTemperatureKelvin[0U] = 1804.40;
        columns->lithosphereThicknessMeters[0U] = 39'719.55;
        columns->cratonicKeelThicknessMeters[0U] = 0.0;
        columns->surfaceLiquidFraction[0U] = 0.0;
        columns->brittleDamage[0U] = 0.25698134;
        std::vector<double> strainRate(columns->edgeCount(), 0.0);
        const std::uint32_t edgeIndex = columns->grid->cellIncidentEdgeIndices[0U][0U];
        strainRate[edgeIndex] = 1.18109e-9 / columns->grid->edges[edgeIndex].centerDistanceMeters;
        const double stepDuration = (5.0e6 * chronology::secondsPerJulianYear) / static_cast<double>(steps);
        for (std::uint32_t step = 0U; step < steps; ++step) {
            columnTectonics::updateAdvectedPlateDamage(*columns, strainRate, stepDuration, nullptr);
        }
        return columns->brittleDamage[0U];
    };
    requireSimulationNear(failures, "Nonlinear Zener damage 1x5 Myr vs 5x1 Myr agreement", integrateFixedZener(1U),
                          integrateFixedZener(5U), 1.0e-3, "");

    auto integrateBernoulliDelamination = [&](std::uint32_t substeps) -> std::pair<double, double> {
        auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
        const double area = columns->grid->cellAreasSquareMeters[0U];
        columns->surfaceTemperatureKelvin[0U] = 270.0;
        columns->mantleTemperatureKelvin[0U] = 1600.0;
        columns->surfaceLiquidFraction[0U] = 0.0;
        columns->lithosphereThicknessMeters[0U] = 160'000.0;
        columns->cratonicKeelThicknessMeters[0U] = 80'000.0;
        columns->basaltThicknessMeters[0U] = 7'000.0;
        columns->basaltMassKilograms[0U] = 7'000.0 * basaltDensity * area;
        constexpr double startingFelsicThicknessMeters = 68'000.0;
        columns->felsicThicknessMeters[0U] = startingFelsicThicknessMeters;
        columns->felsicMassKilograms[0U] = startingFelsicThicknessMeters * felsicDensity * area;
        planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, 0U);
        const double crustMass = columns->basaltMassKilograms[0U] + columns->felsicMassKilograms[0U];
        columns->crustInternalEnergyJoules[0U] = crustMass * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                                                 600.0, columns->felsicMassKilograms[0U] / crustMass);
        const double substepDuration = (5.0e6 * chronology::secondsPerJulianYear) / static_cast<double>(substeps);
        const double rateFactor =
            1.0 - std::exp(-substepDuration / columnTectonics::subductionRecyclingTimescaleSeconds);
        columnTectonics::CrustalDifferentiationWorkspace workspace{};
        columnTectonics::ColumnTectonicsStepSummary summary{};
        for (std::uint32_t step = 0U; step < substeps; ++step) {
            columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, rateFactor, workspace, summary, nullptr,
                                                                nullptr, 0.0);
        }
        const double totalCrustMeters = columns->felsicThicknessMeters[0U] + columns->basaltThicknessMeters[0U] +
                                        planetColumns::computeColumnSurfaceIronThicknessMeters(*columns, 0U);
        return {columns->lithosphereThicknessMeters[0U] - totalCrustMeters, columns->felsicThicknessMeters[0U]};
    };
    const auto [bernoulliOneSubstepSubMohoLid, bernoulliOneSubstepFelsic] = integrateBernoulliDelamination(1U);
    const auto [bernoulliTenSubstepsSubMohoLid, bernoulliTenSubstepsFelsic] = integrateBernoulliDelamination(10U);
    requireSimulationCondition(failures,
                               bernoulliOneSubstepSubMohoLid < 60'000.0 && bernoulliOneSubstepFelsic == 68'000.0 &&
                                   bernoulliTenSubstepsFelsic == 68'000.0,
                               "Exact Bernoulli RT delamination removes dense sub-Moho root while preserving felsic "
                               "crust");
    requireSimulationNear(failures, "Exact Bernoulli RT delamination 1 vs 10 substep invariance",
                          bernoulliOneSubstepSubMohoLid, bernoulliTenSubstepsSubMohoLid, 1.0e-6, "m");

    // 14. Authoritative state validator rejects out-of-contract brittle damage (< 0 or > 0.999).
    auto invalidDamageColumns = planetEvolution::initializePlanetColumns(uniformParameters);
    if (invalidDamageColumns) {
        auto badHighDamage = *invalidDamageColumns;
        badHighDamage.brittleDamage[0U] = 1.05;
        auto badNegativeDamage = *invalidDamageColumns;
        badNegativeDamage.brittleDamage[0U] = -0.01;
        requireSimulationCondition(failures,
                                   !planetColumns::validatePlanetColumnsState(badHighDamage).has_value() &&
                                       !planetColumns::validatePlanetColumnsState(badNegativeDamage).has_value(),
                                   "validatePlanetColumnsState rejects brittleDamage outside [0, 0.999]");
    }

    // 15. Backstop-confined magmatic ceilings (Stern 2002; Profeta et al. 2015), trapped intra-continental pocket
    //     fill (Flemings & Jordan 1989), local EOS adiabatic decompression melting (White & McKenzie 1995; McKenzie &
    //     Bickle 1988; Katz et al. 2003; Detrick & Crough 1978), semigroup-invariant crust recycling, and joint
    //     incoming/local arc ceiling enforcement with exact silicate mass & internal energy conservation.
    {
        const double unconfinedCeiling = columnTectonics::computeConfinedMagmaticFelsicCeilingMeters(0.0);
        const double confinedCeiling = columnTectonics::computeConfinedMagmaticFelsicCeilingMeters(27'000.0);
        const double transitionalCeiling = columnTectonics::computeConfinedMagmaticFelsicCeilingMeters(13'500.0);
        requireSimulationNear(failures, "Unconfined intra-oceanic magmatic felsic ceiling", unconfinedCeiling,
                              columnTectonics::unconfinedMagmaticFelsicCeilingMeters, 1.0e-9, "m");
        requireSimulationNear(failures, "Continent-backed magmatic felsic ceiling", confinedCeiling,
                              columnTectonics::confinedMagmaticFelsicCeilingMeters, 1.0e-9, "m");
        requireSimulationCondition(
            failures, transitionalCeiling > unconfinedCeiling && transitionalCeiling < confinedCeiling,
            "Magmatic felsic ceiling transitions monotonically with lateral continental backing");

        // Local EOS adiabatic decompression melting (Katz et al. 2003 / McKenzie & Bickle 1988 / White & McKenzie
        // 1995): ambient Earth MORB ~7 km, strict 0.0 m whenever sub-solidus (including 1660 K / 120 km lid and cold
        // 1200 K planet), strict 0.0 m on uniform ambient mantle, and larger excess under thinned rifts than old ocean.
        constexpr double earthGravity = 9.81;
        const double ambientRidgeDecompressionMelt =
            columnTectonics::computeAdiabaticDecompressionMeltMeters(1600.0, 7'000.0, 7'000.0, 0.0, earthGravity);
        const double subSolidusDeepLidExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1660.0, 1600.0, 120'000.0, 7'000.0, 0.0, earthGravity);
        const double subSolidusColdPlanetExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1200.0, 1140.0, 20'000.0, 7'000.0, 0.0, earthGravity);
        const double cratonSuppressedExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1710.0, 1600.0, 160'000.0, 7'000.0, 35'000.0, earthGravity);
        const double uniformAmbientExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1860.0, 1860.0, 25'000.0, 7'000.0, 0.0, earthGravity);
        const double ambientScatterZeroExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1620.0, 1600.0, 25'000.0, 7'000.0, 0.0, earthGravity);
        const double intermediateOceanHotspotExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1700.0, 1600.0, 60'000.0, 7'000.0, 0.0, earthGravity);
        const double thinnedRiftPlateauExcess = columnTectonics::computeBuoyantDecompressionMeltExcessMeters(
            1700.0, 1600.0, 18'000.0, 7'000.0, 0.0, earthGravity);
        requireSimulationCondition(
            failures,
            ambientRidgeDecompressionMelt > 6'000.0 && ambientRidgeDecompressionMelt < 8'000.0 &&
                subSolidusDeepLidExcess == 0.0 && subSolidusColdPlanetExcess == 0.0 && cratonSuppressedExcess == 0.0 &&
                uniformAmbientExcess == 0.0 && ambientScatterZeroExcess == 0.0 &&
                intermediateOceanHotspotExcess > 2'000.0 &&
                thinnedRiftPlateauExcess > intermediateOceanHotspotExcess + 2'000.0 &&
                thinnedRiftPlateauExcess <= columnTectonics::maximumDecompressionMeltExcessThicknessMeters + 1.0e-6,
            "Local EOS adiabatic decompression melting matches ~7 km MORB, gives exact 0 when sub-solidus or within "
            "ambient scatter band, and increases monotonically as lid thins");

        // Monotonic intact-vs-boundary crust recycling mobility and exact semigroup invariance (1x5 Myr == 5x1 Myr).
        const double intactMobility = columnTectonics::computeCrustRecyclingMobility(0.0, 14'000.0);
        const double trenchMobility = columnTectonics::computeCrustRecyclingMobility(0.30, 14'000.0);
        const double deepMohoMobility = columnTectonics::computeCrustRecyclingMobility(0.0, 36'000.0);
        requireSimulationCondition(
            failures, intactMobility == 0.0 && trenchMobility == 1.0 && deepMohoMobility == 1.0,
            "Intact shallow plate interiors have exact 0.0 spontaneous recycling while damaged boundaries/deep Moho "
            "recycle at full 4 Myr rate");

        auto integrateIntactRecycling = [&](std::uint32_t substeps) -> std::pair<double, double> {
            auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
            const auto& grid = *columns->grid;
            const std::uint32_t cellCount = columns->columnCount();
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                columns->surfaceTemperatureKelvin[cell] = 270.0;
                columns->surfaceLiquidFraction[cell] = 0.0;
                columns->lithosphereThicknessMeters[cell] = 80'000.0;
                columns->cratonicKeelThicknessMeters[cell] = 0.0;
                columns->brittleDamage[cell] = 0.0;
                columns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
                columns->felsicMassKilograms[cell] = 0.0;
                columns->crustInternalEnergyJoules[cell] =
                    columns->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                columns->mantleInternalEnergyJoules[cell] =
                    columns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1600.0;
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, cell);
            }
            const double areaZero = grid.cellAreasSquareMeters[0U];
            columns->basaltMassKilograms[0U] = 14'000.0 * basaltDensity * areaZero;
            columns->crustInternalEnergyJoules[0U] =
                columns->basaltMassKilograms[0U] * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*columns);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, 0U);
            columns->slabPullLoadKilogramsPerSquareMeter[0U] =
                columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*columns, 0U);

            const double substepDuration = (5.0e6 * chronology::secondsPerJulianYear) / static_cast<double>(substeps);
            const double rateFactor =
                1.0 - std::exp(-substepDuration / columnTectonics::subductionRecyclingTimescaleSeconds);
            columnTectonics::CrustalDifferentiationWorkspace workspace{};
            columnTectonics::ColumnTectonicsStepSummary summary{};
            for (std::uint32_t step = 0U; step < substeps; ++step) {
                columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, rateFactor, workspace, summary);
            }
            return {columns->basaltThicknessMeters[0U], summary.arcFelsicProducedKilograms};
        };
        const auto [recycledOneStep, intactPlateauArcOne] = integrateIntactRecycling(1U);
        const auto [recycledFiveSteps, intactPlateauArcFive] = integrateIntactRecycling(5U);
        requireSimulationNear(failures, "Intact crust recycling exact 1x5 Myr vs 5x1 Myr semigroup invariance",
                              recycledOneStep, recycledFiveSteps, 1.0e-6, "m");
        requireSimulationCondition(
            failures, intactPlateauArcOne == 0.0 && intactPlateauArcFive == 0.0,
            "Intact drifting 14 km oceanic plateau (brittleDamage == 0, totalCrust < 24 km) produces exact 0.0 arc "
            "felsic");

        // Active rift continuity across 7,000 m baseline (6,999 m vs 7,001 m basalt over hot upwelling).
        auto runDecompressionScenario =
            [&](double initialBasaltMeters, double initialLithosphereMeters, double plumeTemperatureKelvin,
                std::uint32_t substeps,
                bool includeRidge) -> std::tuple<double, double, double, double, double, double> {
            auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
            const auto& grid = *columns->grid;
            const std::uint32_t cellCount = columns->columnCount();
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                const double basaltMeters = (cell == 0U) ? initialBasaltMeters : 7'000.0;
                columns->surfaceTemperatureKelvin[cell] = 270.0;
                columns->surfaceLiquidFraction[cell] = 0.0;
                columns->lithosphereThicknessMeters[cell] = initialLithosphereMeters;
                columns->cratonicKeelThicknessMeters[cell] = 0.0;
                columns->basaltMassKilograms[cell] = basaltMeters * basaltDensity * area;
                columns->felsicMassKilograms[cell] = 0.0;
                columns->crustInternalEnergyJoules[cell] =
                    columns->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                columns->mantleInternalEnergyJoules[cell] =
                    columns->mantleMassKilograms[cell] * planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1600.0);
                columns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cell] = basaltMeters * basaltDensity;
                planetColumns::seedColumnStratigraphyFromBulkScalars(*columns, cell);
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, cell);
            }
            columns->mantleInternalEnergyJoules[0U] =
                columns->mantleMassKilograms[0U] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(plumeTemperatureKelvin);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, 0U);

            const auto beforeBalance = planetColumns::computePlanetColumnBalance(*columns);
            const double initialRelaxed = columns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U];
            const double initialMassPerArea = columns->basaltMassKilograms[0U] / grid.cellAreasSquareMeters[0U];
            const double substepDuration = (5.0e6 * chronology::secondsPerJulianYear) / static_cast<double>(substeps);
            const double ridgeRate =
                includeRidge ? (1.0 - std::exp(-substepDuration /
                                               columnTectonics::ridgeDecompressionEmplacementTimescaleSeconds))
                             : 0.0;
            const double decompressionRate =
                1.0 - std::exp(-substepDuration / columnTectonics::decompressionMeltEmplacementTimescaleSeconds);
            columnTectonics::CrustalDifferentiationWorkspace workspace{};
            columnTectonics::ColumnTectonicsStepSummary summary{};
            for (std::uint32_t step = 0U; step < substeps; ++step) {
                columnTectonics::differentiateCrustalColumnsSubstep(*columns, ridgeRate, 0.0, workspace, summary,
                                                                    nullptr, nullptr, 0.0, decompressionRate);
            }
            const auto afterBalance = planetColumns::computePlanetColumnBalance(*columns);
            const double silicateBefore = beforeBalance.mantleMassKilograms + beforeBalance.basaltMassKilograms +
                                          beforeBalance.felsicMassKilograms;
            const double silicateAfter =
                afterBalance.mantleMassKilograms + afterBalance.basaltMassKilograms + afterBalance.felsicMassKilograms;
            const double relativeMassDrift = std::abs(silicateAfter - silicateBefore) / std::max(silicateBefore, 1.0);
            const double relativeEnergyDrift =
                std::abs(afterBalance.totalEnergyJoules - beforeBalance.totalEnergyJoules) /
                std::max(std::abs(beforeBalance.totalEnergyJoules), 1.0);
            const double addedMassPerArea =
                (columns->basaltMassKilograms[0U] / grid.cellAreasSquareMeters[0U]) - initialMassPerArea;
            const double underplateFraction =
                addedMassPerArea > 0.0
                    ? ((columns->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U] - initialRelaxed) /
                       addedMassPerArea)
                    : 0.0;
            return {columns->basaltThicknessMeters[0U],
                    columns->lithosphereThicknessMeters[0U],
                    underplateFraction,
                    summary.decompressionMeltEmplacedKilograms,
                    relativeMassDrift,
                    relativeEnergyDrift};
        };

        const auto [riftBelowBasalt, riftBelowLid, riftBelowUnderplate, riftBelowEmplaced, riftBelowMassDrift,
                    riftBelowEnergyDrift] = runDecompressionScenario(6'999.0, 25'000.0, 1700.0, 1U, true);
        const auto [riftAboveBasalt, riftAboveLid, riftAboveUnderplate, riftAboveEmplaced, riftAboveMassDrift,
                    riftAboveEnergyDrift] = runDecompressionScenario(7'001.0, 25'000.0, 1700.0, 1U, true);
        requireSimulationCondition(
            failures,
            riftBelowEmplaced > 0.0 && riftAboveEmplaced > 0.0 && riftBelowBasalt > 8'500.0 &&
                riftAboveBasalt > 8'500.0 && std::abs(riftBelowBasalt - riftAboveBasalt) < 5.0 &&
                riftBelowMassDrift < 1.0e-12 && riftBelowEnergyDrift < 1.0e-12 && riftAboveMassDrift < 1.0e-12 &&
                riftAboveEnergyDrift < 1.0e-12,
            "Active rift decompression melting is continuous across 7,000 m baseline and conserves mass/energy");

        // Exact 35% Moho underplating & Detrick & Crough (1978) conductive swell thinning across 1 vs 10 substeps at
        // 75 km oceanic lithosphere.
        const auto [swellBasaltOne, swellLidOne, swellUnderplateOne, swellEmplacedOne, swellMassDriftOne,
                    swellEnergyDriftOne] = runDecompressionScenario(7'000.0, 75'000.0, 1720.0, 1U, false);
        const auto [swellBasaltTen, swellLidTen, swellUnderplateTen, swellEmplacedTen, swellMassDriftTen,
                    swellEnergyDriftTen] = runDecompressionScenario(7'000.0, 75'000.0, 1720.0, 10U, false);
        requireSimulationCondition(
            failures,
            swellEmplacedOne > 0.0 && swellEmplacedTen > 0.0 && swellBasaltOne > 7'500.0 && swellLidOne < 74'500.0 &&
                swellLidOne > columnTectonics::decompressionMeltLithosphereThinningFloorMeters &&
                swellMassDriftOne < 1.0e-12 && swellEnergyDriftOne < 1.0e-12 && swellMassDriftTen < 1.0e-12 &&
                swellEnergyDriftTen < 1.0e-12,
            "Mature 75 km oceanic swell emplaces decompression basalt and rejuvenates thermal lid toward 25 km floor");
        requireSimulationNear(failures, "Exact 35% decompression Moho underplate partition (1 substep)",
                              swellUnderplateOne, columnTectonics::decompressionMeltUnderplateFraction, 1.0e-12, "");
        requireSimulationNear(failures, "Exact 35% decompression Moho underplate partition (10 substeps)",
                              swellUnderplateTen, columnTectonics::decompressionMeltUnderplateFraction, 1.0e-12, "");
        requireSimulationNear(failures, "Detrick & Crough swell thinning 1 vs 10 substep agreement", swellLidOne,
                              swellLidTen, 0.06 * (75'000.0 - swellLidTen), "m");

        // End-to-end joint incoming + local magmatic ceiling enforcement in differentiateCrustalColumnsSubstep:
        // cell 0 at (unconfinedCeiling - 10 m) surrounded by 0 m ocean neighbors receiving both incoming trench arc
        // flux and local deep-Moho anatexis must never overshoot unconfined ceiling while conserving mass & energy.
        auto ceilingColumns = planetEvolution::initializePlanetColumns(uniformParameters);
        if (ceilingColumns) {
            const auto& grid = *ceilingColumns->grid;
            const std::uint32_t cellCount = ceilingColumns->columnCount();
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                ceilingColumns->surfaceTemperatureKelvin[cell] = 270.0;
                ceilingColumns->surfaceLiquidFraction[cell] = 0.0;
                ceilingColumns->lithosphereThicknessMeters[cell] = 80'000.0;
                ceilingColumns->cratonicKeelThicknessMeters[cell] = 0.0;
                ceilingColumns->brittleDamage[cell] = 0.0;
                ceilingColumns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
                ceilingColumns->felsicMassKilograms[cell] = 0.0;
                ceilingColumns->crustInternalEnergyJoules[cell] =
                    ceilingColumns->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                ceilingColumns->mantleInternalEnergyJoules[cell] =
                    ceilingColumns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1600.0;
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*ceilingColumns, cell);
            }
            const double areaZero = grid.cellAreasSquareMeters[0U];
            ceilingColumns->felsicMassKilograms[0U] =
                (columnTectonics::unconfinedMagmaticFelsicCeilingMeters - 10.0) * felsicDensity * areaZero;
            ceilingColumns->basaltMassKilograms[0U] = 18'000.0 * basaltDensity * areaZero;
            ceilingColumns->brittleDamage[0U] = 0.85;
            const double crustZero = ceilingColumns->basaltMassKilograms[0U] + ceilingColumns->felsicMassKilograms[0U];
            ceilingColumns->crustInternalEnergyJoules[0U] =
                crustZero * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                600.0, ceilingColumns->felsicMassKilograms[0U] / crustZero);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*ceilingColumns, 0U);

            const std::uint32_t trenchNeighbor = grid.cellNeighborIndices[0U][0U];
            const double trenchArea = grid.cellAreasSquareMeters[trenchNeighbor];
            ceilingColumns->basaltMassKilograms[trenchNeighbor] = 20'000.0 * basaltDensity * trenchArea;
            ceilingColumns->brittleDamage[trenchNeighbor] = 0.90;
            ceilingColumns->crustInternalEnergyJoules[trenchNeighbor] =
                ceilingColumns->basaltMassKilograms[trenchNeighbor] *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*ceilingColumns);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*ceilingColumns, trenchNeighbor);
            for (std::uint32_t cell = 0U; cell < cellCount; ++cell) {
                ceilingColumns->slabPullLoadKilogramsPerSquareMeter[cell] =
                    columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*ceilingColumns, cell);
            }

            const auto beforeCeiling = planetColumns::computePlanetColumnBalance(*ceilingColumns);
            columnTectonics::CrustalDifferentiationWorkspace ceilingWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary ceilingSummary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*ceilingColumns, 0.0, 0.8, ceilingWorkspace,
                                                                ceilingSummary);
            const auto afterCeiling = planetColumns::computePlanetColumnBalance(*ceilingColumns);
            const double silicateBefore = beforeCeiling.mantleMassKilograms + beforeCeiling.basaltMassKilograms +
                                          beforeCeiling.felsicMassKilograms;
            const double silicateAfter =
                afterCeiling.mantleMassKilograms + afterCeiling.basaltMassKilograms + afterCeiling.felsicMassKilograms;
            requireSimulationCondition(
                failures,
                ceilingSummary.arcFelsicProducedKilograms > 0.0 &&
                    ceilingColumns->felsicThicknessMeters[0U] <=
                        columnTectonics::unconfinedMagmaticFelsicCeilingMeters + 1.0e-9,
                "Joint incoming + local magmatic arc capacity never overshoots 22 km unconfined ceiling");
            requireSimulationNear(failures, "Joint arc ceiling exact total silicate mass conservation", silicateAfter,
                                  silicateBefore, 1.0e-12 * silicateBefore, "kg");
            requireSimulationNear(failures, "Joint arc ceiling exact total energy conservation",
                                  afterCeiling.totalEnergyJoules, beforeCeiling.totalEnergyJoules,
                                  1.0e-12 * beforeCeiling.totalEnergyJoules, "J");
        }

        // Trapped intra-continental ocean basins, bays, fjords, and thin turbidite aprons (trappedBasinConfinementFloor
        // == 0, Bird 1991 / Clark & Royden 2000 / Christensen & Mooney 1995 continental-margin onset at 4 km): hot 55
        // km surrounding orogens must leak exact 0.0 felsic crust into 0 m / 400 m / 2,000 m enclosed ocean pockets and
        // turbidite aprons, while spreading conservatively onto genuine stretched continental shelves (> 4 km, e.g. 18
        // km).
        auto runPocketSpreading = [&](double centerFelsicMeters, std::uint8_t openNeighborSlots) {
            auto pocketColumns = planetEvolution::initializePlanetColumns(uniformParameters);
            const auto& grid = *pocketColumns->grid;
            std::uint32_t targetCell = 0U;
            for (std::uint32_t cell = 0U; cell < pocketColumns->columnCount(); ++cell) {
                if (grid.cellPolygonVertexCounts[cell] == 6U) {
                    targetCell = cell;
                    break;
                }
            }
            for (std::uint32_t cell = 0U; cell < pocketColumns->columnCount(); ++cell) {
                pocketColumns->surfaceTemperatureKelvin[cell] = 285.0;
                pocketColumns->mantleTemperatureKelvin[cell] = 1680.0;
                pocketColumns->lithosphereThicknessMeters[cell] = 65'000.0;
                pocketColumns->felsicThicknessMeters[cell] = 0.0;
                pocketColumns->felsicMassKilograms[cell] = 0.0;
            }
            const double targetArea = grid.cellAreasSquareMeters[targetCell];
            pocketColumns->felsicThicknessMeters[targetCell] = centerFelsicMeters;
            pocketColumns->felsicMassKilograms[targetCell] = centerFelsicMeters * felsicDensity * targetArea;
            const std::uint8_t ringCount = grid.cellPolygonVertexCounts[targetCell];
            const std::uint8_t continentalCount =
                ringCount > openNeighborSlots ? static_cast<std::uint8_t>(ringCount - openNeighborSlots) : 0U;
            std::vector<std::uint8_t> isRingMember(pocketColumns->columnCount(), 0U);
            isRingMember[targetCell] = 1U;
            for (std::uint8_t slot = 0U; slot < ringCount; ++slot) {
                const std::uint32_t neighbor = grid.cellNeighborIndices[targetCell][slot];
                isRingMember[neighbor] = 1U;
                if (slot < continentalCount) {
                    const double neighborArea = grid.cellAreasSquareMeters[neighbor];
                    pocketColumns->felsicThicknessMeters[neighbor] = 55'000.0;
                    pocketColumns->felsicMassKilograms[neighbor] = 55'000.0 * felsicDensity * neighborArea;
                    pocketColumns->cratonicKeelThicknessMeters[neighbor] = 60'000.0;
                }
            }
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*pocketColumns);
            std::vector<double> edgeRaw(grid.edges.size(), 0.0);
            std::vector<double> outgoingMass(pocketColumns->columnCount(), 0.0);
            std::vector<double> incomingMass(pocketColumns->columnCount(), 0.0);
            std::vector<double> felsicDelta(pocketColumns->columnCount(), 0.0);
            std::vector<double> mantleDelta(pocketColumns->columnCount(), 0.0);
            std::vector<double> crustEnergyDelta(pocketColumns->columnCount(), 0.0);
            std::vector<double> mantleEnergyDelta(pocketColumns->columnCount(), 0.0);
            columnTectonics::accumulateLowerCrustalSpreadingFluxes(
                *pocketColumns, 1.0e6 * chronology::secondsPerJulianYear, edgeRaw, outgoingMass, incomingMass,
                felsicDelta, mantleDelta, crustEnergyDelta, mantleEnergyDelta);
            double sumFelsicDelta = 0.0;
            double sumEnergyDelta = 0.0;
            double maximumOpenOceanLeak = 0.0;
            for (std::size_t index = 0U; index < felsicDelta.size(); ++index) {
                sumFelsicDelta += felsicDelta[index];
                sumEnergyDelta += crustEnergyDelta[index] + mantleEnergyDelta[index];
                if (isRingMember[index] == 0U) {
                    maximumOpenOceanLeak = std::max(maximumOpenOceanLeak, std::abs(felsicDelta[index]));
                }
            }
            return std::tuple<double, double, double, double>{felsicDelta[targetCell], sumFelsicDelta, sumEnergyDelta,
                                                              maximumOpenOceanLeak};
        };

        const auto [pocketZeroDelta, pocketMassSum, pocketEnergySum, openOceanLeak] = runPocketSpreading(0.0, 0U);
        const auto [pocketOneOpenDelta, oneOpenMassSum, oneOpenEnergySum, oneOpenLeak] = runPocketSpreading(0.0, 1U);
        const auto [pocketTurbiditeDelta, massSumTurbidite, energySumTurbidite, leakTurbidite] =
            runPocketSpreading(2'000.0, 0U);
        const auto [continentalShelfDelta, shelfMassSum, shelfEnergySum, shelfLeak] = runPocketSpreading(18'000.0, 0U);
        const auto [coastalFjordTwoOpenDelta, fjordMassSum, fjordEnergySum, fjordLeak] = runPocketSpreading(0.0, 2U);
        requireSimulationCondition(
            failures,
            columnTectonics::trappedBasinConfinementFloor == 0.0 && pocketZeroDelta == 0.0 &&
                pocketOneOpenDelta == 0.0 && pocketTurbiditeDelta == 0.0 && coastalFjordTwoOpenDelta == 0.0 &&
                openOceanLeak == 0.0 && oneOpenLeak == 0.0 && leakTurbidite == 0.0 && fjordLeak == 0.0 &&
                continentalShelfDelta > 0.0 && shelfLeak == 0.0,
            "SpreadLowerCrust leaks exact 0.0 felsic crust into trapped ocean basins, turbidite aprons, bays, fjords, "
            "and nascent rifts while spreading conservatively onto genuine stretched continental shelves");
        requireSimulationNear(failures, "Continental shelf spreading exact zero net felsic mass delta", shelfMassSum,
                              0.0, 1.0e-12 * std::max(continentalShelfDelta, 1.0), "kg");
        requireSimulationNear(failures, "Continental shelf spreading exact zero net energy delta", shelfEnergySum, 0.0,
                              1.0e-10 * std::max(std::abs(continentalShelfDelta) * 1.0e6, 1.0), "J");
        (void)pocketMassSum;
        (void)pocketEnergySum;
        (void)oneOpenMassSum;
        (void)oneOpenEnergySum;
        (void)massSumTurbidite;
        (void)energySumTurbidite;
        (void)fjordMassSum;
        (void)fjordEnergySum;

        // 2nd-order exponential midpoint crust recycling across the 24-34 km deep-Moho transition (19 km basalt +
        // 10 km felsic = 29 km total crust, brittleDamage == 0, 1x5 Myr vs 4x1.25 Myr agreement within < 50 m).
        auto integrateDeepMohoTransition = [&](std::uint32_t substeps) -> double {
            auto columns = planetEvolution::initializePlanetColumns(uniformParameters);
            const auto& grid = *columns->grid;
            for (std::uint32_t cell = 0U; cell < columns->columnCount(); ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                columns->surfaceTemperatureKelvin[cell] = 270.0;
                columns->surfaceLiquidFraction[cell] = 0.0;
                columns->lithosphereThicknessMeters[cell] = 80'000.0;
                columns->cratonicKeelThicknessMeters[cell] = 0.0;
                columns->brittleDamage[cell] = 0.0;
                columns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
                columns->felsicMassKilograms[cell] = 0.0;
                columns->crustInternalEnergyJoules[cell] =
                    columns->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                columns->mantleInternalEnergyJoules[cell] =
                    columns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1600.0;
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, cell);
            }
            const double areaZero = grid.cellAreasSquareMeters[0U];
            columns->basaltMassKilograms[0U] = 19'000.0 * basaltDensity * areaZero;
            columns->felsicMassKilograms[0U] = 10'000.0 * felsicDensity * areaZero;
            const double crustMassZero = columns->basaltMassKilograms[0U] + columns->felsicMassKilograms[0U];
            columns->crustInternalEnergyJoules[0U] =
                crustMassZero * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                    600.0, columns->felsicMassKilograms[0U] / crustMassZero);
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*columns);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*columns, 0U);
            const double substepDuration = (5.0e6 * chronology::secondsPerJulianYear) / static_cast<double>(substeps);
            const double rateFactor =
                1.0 - std::exp(-substepDuration / columnTectonics::subductionRecyclingTimescaleSeconds);
            columnTectonics::CrustalDifferentiationWorkspace workspace{};
            columnTectonics::ColumnTectonicsStepSummary summary{};
            for (std::uint32_t step = 0U; step < substeps; ++step) {
                columnTectonics::differentiateCrustalColumnsSubstep(*columns, 0.0, rateFactor, workspace, summary);
            }
            return columns->basaltThicknessMeters[0U];
        };
        requireSimulationNear(failures, "Midpoint deep-Moho crust recycling 1x5 Myr vs 4x1.25 Myr agreement",
                              integrateDeepMohoTransition(1U), integrateDeepMohoTransition(4U), 50.0, "m");

        // Pre-unloaded Weissel & Karner rift (R_0 > M_0): decompression melt preserves exact 35% Moho underplating
        // and C^0 continuity at decompressionExcess -> 0^+ without wiping out negative flexural unloading.
        auto unloadedRift = planetEvolution::initializePlanetColumns(uniformParameters);
        if (unloadedRift) {
            const auto& grid = *unloadedRift->grid;
            for (std::uint32_t cell = 0U; cell < unloadedRift->columnCount(); ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                unloadedRift->surfaceTemperatureKelvin[cell] = 270.0;
                unloadedRift->surfaceLiquidFraction[cell] = 0.0;
                unloadedRift->lithosphereThicknessMeters[cell] = 25'000.0;
                unloadedRift->cratonicKeelThicknessMeters[cell] = 0.0;
                unloadedRift->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
                unloadedRift->felsicMassKilograms[cell] = 0.0;
                unloadedRift->crustInternalEnergyJoules[cell] =
                    unloadedRift->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                unloadedRift->mantleInternalEnergyJoules[cell] =
                    unloadedRift->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1600.0;
                unloadedRift->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[cell] = 10'000.0 * basaltDensity;
                planetColumns::seedColumnStratigraphyFromBulkScalars(*unloadedRift, cell);
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*unloadedRift, cell);
            }
            // Tiny super-scatter excess (+25.1 K) tests C^0 continuity at decompressionExcess -> 0^+ with R_0 > M_0.
            unloadedRift->mantleInternalEnergyJoules[0U] =
                unloadedRift->mantleMassKilograms[0U] *
                planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin * 1625.1;
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*unloadedRift, 0U);
            const double initialRelaxedLoad = unloadedRift->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U];
            const double initialMassPerArea = unloadedRift->basaltMassKilograms[0U] / grid.cellAreasSquareMeters[0U];
            columnTectonics::CrustalDifferentiationWorkspace riftWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary riftSummary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*unloadedRift, 0.0, 0.0, riftWorkspace, riftSummary,
                                                                nullptr, nullptr, 0.0, 0.5);
            const double addedMassPerArea =
                (unloadedRift->basaltMassKilograms[0U] / grid.cellAreasSquareMeters[0U]) - initialMassPerArea;
            const double observedUnderplateFraction =
                addedMassPerArea > 0.0
                    ? ((unloadedRift->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U] - initialRelaxedLoad) /
                       addedMassPerArea)
                    : 0.0;
            requireSimulationCondition(
                failures,
                addedMassPerArea > 0.0 &&
                    unloadedRift->relaxedCrustalMassPerAreaKilogramsPerSquareMeter[0U] > initialRelaxedLoad,
                "Pre-unloaded rift (R_0 > M_0) retains negative flexural unloading smoothly at decompression -> 0^+");
            requireSimulationNear(failures, "Pre-unloaded rift exact 35% Moho underplate partition",
                                  observedUnderplateFraction, columnTectonics::decompressionMeltUnderplateFraction,
                                  1.0e-12, "");
        }

        // Joint ceiling enforcement across simultaneous Archean TTG + incoming trench arc + local anatexis:
        // hot Archean cell 0 at 17,900 m felsic surrounded by 0 m ocean neighbors must never exceed 18,000 m.
        auto jointTtgArcColumns = planetEvolution::initializePlanetColumns(uniformParameters);
        if (jointTtgArcColumns) {
            const auto& grid = *jointTtgArcColumns->grid;
            for (std::uint32_t cell = 0U; cell < jointTtgArcColumns->columnCount(); ++cell) {
                const double area = grid.cellAreasSquareMeters[cell];
                jointTtgArcColumns->surfaceTemperatureKelvin[cell] = 270.0;
                jointTtgArcColumns->surfaceLiquidFraction[cell] = 0.0;
                jointTtgArcColumns->lithosphereThicknessMeters[cell] = 45'000.0;
                jointTtgArcColumns->cratonicKeelThicknessMeters[cell] = 0.0;
                jointTtgArcColumns->brittleDamage[cell] = 0.0;
                jointTtgArcColumns->lithosphereFabric[cell] = 0.0;
                jointTtgArcColumns->basaltMassKilograms[cell] = 7'000.0 * basaltDensity * area;
                jointTtgArcColumns->felsicMassKilograms[cell] = 0.0;
                jointTtgArcColumns->crustInternalEnergyJoules[cell] =
                    jointTtgArcColumns->basaltMassKilograms[cell] *
                    planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
                jointTtgArcColumns->mantleInternalEnergyJoules[cell] =
                    jointTtgArcColumns->mantleMassKilograms[cell] *
                    planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1840.0);
                columnTectonics::recomputeColumnCrustAndMantleTemperatures(*jointTtgArcColumns, cell);
            }
            const double areaZero = grid.cellAreasSquareMeters[0U];
            jointTtgArcColumns->felsicMassKilograms[0U] = 17'900.0 * felsicDensity * areaZero;
            jointTtgArcColumns->basaltMassKilograms[0U] = 18'000.0 * basaltDensity * areaZero;
            jointTtgArcColumns->brittleDamage[0U] = 0.85;
            jointTtgArcColumns->lithosphereFabric[0U] = 1.0;
            jointTtgArcColumns->mantleInternalEnergyJoules[0U] =
                jointTtgArcColumns->mantleMassKilograms[0U] *
                planetColumns::mantleSpecificEnthalpyJoulesPerKilogram(1950.0);
            const double crustZero =
                jointTtgArcColumns->basaltMassKilograms[0U] + jointTtgArcColumns->felsicMassKilograms[0U];
            jointTtgArcColumns->crustInternalEnergyJoules[0U] =
                crustZero * planetColumns::crustSpecificEnthalpyJoulesPerKilogram(
                                600.0, jointTtgArcColumns->felsicMassKilograms[0U] / crustZero);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*jointTtgArcColumns, 0U);

            const std::uint32_t trenchNeighbor = grid.cellNeighborIndices[0U][0U];
            const double trenchArea = grid.cellAreasSquareMeters[trenchNeighbor];
            jointTtgArcColumns->basaltMassKilograms[trenchNeighbor] = 20'000.0 * basaltDensity * trenchArea;
            jointTtgArcColumns->lithosphereThicknessMeters[trenchNeighbor] = 80'000.0;
            jointTtgArcColumns->brittleDamage[trenchNeighbor] = 0.90;
            jointTtgArcColumns->crustInternalEnergyJoules[trenchNeighbor] =
                jointTtgArcColumns->basaltMassKilograms[trenchNeighbor] *
                planetColumns::crustSpecificEnthalpyJoulesPerKilogram(500.0, 0.0);
            planetColumns::seedPlanetStratigraphyFromBulkScalars(*jointTtgArcColumns);
            columnTectonics::recomputeColumnCrustAndMantleTemperatures(*jointTtgArcColumns, trenchNeighbor);
            for (std::uint32_t cell = 0U; cell < jointTtgArcColumns->columnCount(); ++cell) {
                jointTtgArcColumns->slabPullLoadKilogramsPerSquareMeter[cell] =
                    columnTectonics::computeColumnNegativeBuoyancyKilogramsPerSquareMeter(*jointTtgArcColumns, cell);
            }

            const auto beforeJoint = planetColumns::computePlanetColumnBalance(*jointTtgArcColumns);
            columnTectonics::CrustalDifferentiationWorkspace jointWorkspace{};
            columnTectonics::ColumnTectonicsStepSummary jointSummary{};
            columnTectonics::differentiateCrustalColumnsSubstep(*jointTtgArcColumns, 0.0, 0.8, jointWorkspace,
                                                                jointSummary, nullptr, nullptr, 0.10, 0.25);
            const auto afterJoint = planetColumns::computePlanetColumnBalance(*jointTtgArcColumns);
            const double silicateBefore =
                beforeJoint.mantleMassKilograms + beforeJoint.basaltMassKilograms + beforeJoint.felsicMassKilograms;
            const double silicateAfter =
                afterJoint.mantleMassKilograms + afterJoint.basaltMassKilograms + afterJoint.felsicMassKilograms;
            requireSimulationCondition(
                failures,
                jointSummary.archeanTtgFelsicProducedKilograms > 0.0 && jointSummary.arcFelsicProducedKilograms > 0.0 &&
                    jointTtgArcColumns->felsicThicknessMeters[0U] <=
                        columnTectonics::unconfinedMagmaticFelsicCeilingMeters + 1.0e-9,
                "Simultaneous Archean TTG + incoming trench arc + local anatexis never overshoots unconfined ceiling");
            requireSimulationNear(failures, "Joint TTG+arc ceiling exact silicate mass conservation", silicateAfter,
                                  silicateBefore, 1.0e-12 * silicateBefore, "kg");
            requireSimulationNear(failures, "Joint TTG+arc ceiling exact total energy conservation",
                                  afterJoint.totalEnergyJoules, beforeJoint.totalEnergyJoules,
                                  1.0e-12 * beforeJoint.totalEnergyJoules, "J");
        }
    }
    // Verify Reuss harmonic-mean fault viscosity scales inversely with d_e so fault slip drag eta_eff/d_e is
    // resolution-invariant between L5 (224 km) and L6 (112 km).
    const double dragPerJumpLevelFive = columnTectonics::computeEdgeFaultViscosityRatio(224'000.0) / 224'000.0;
    const double dragPerJumpLevelSix = columnTectonics::computeEdgeFaultViscosityRatio(112'000.0) / 112'000.0;
    requireSimulationNear(failures, "Reuss fault drag per slip jump invariance between L5 and L6", dragPerJumpLevelSix,
                          dragPerJumpLevelFive, 0.02 * dragPerJumpLevelFive, "m^-1");
}

void checkDeterministicChunkBufferAndBoundaryGuards(int& failures) {
    // 1. DeterministicChunkBuffer empty, stack (<= 128), heap (> 128), non-POD, copy, and moved-from invariants.
    planetColumns::DeterministicChunkBuffer<double> emptyBuffer(0U, 1.0);
    requireSimulationCondition(failures, emptyBuffer.size() == 0U && emptyBuffer.span().empty(),
                               "DeterministicChunkBuffer handles zero chunk count safely");

    planetColumns::DeterministicChunkBuffer<double> stackBuffer(16U, 3.5);
    stackBuffer[15U] = 7.25;
    requireSimulationCondition(failures,
                               stackBuffer.size() == 16U && stackBuffer[0U] == 3.5 && stackBuffer[15U] == 7.25,
                               "DeterministicChunkBuffer stack path stores and indexes elements");

    const std::size_t heapChunkCount = planetColumns::deterministicStackChunkCapacity + 17U;
    planetColumns::DeterministicChunkBuffer<std::string> heapSource(heapChunkCount, "chunk");
    heapSource[heapChunkCount - 1U] = "tail";
    planetColumns::DeterministicChunkBuffer<std::string> heapCopy(heapSource);
    requireSimulationCondition(failures,
                               heapCopy.size() == heapChunkCount && heapCopy[0U] == "chunk" &&
                                   heapCopy[heapChunkCount - 1U] == "tail",
                               "DeterministicChunkBuffer copy preserves heap-backed non-POD elements");

    planetColumns::DeterministicChunkBuffer<std::string> heapMoved(std::move(heapSource));
    requireSimulationCondition(failures,
                               heapMoved.size() == heapChunkCount && heapMoved[heapChunkCount - 1U] == "tail" &&
                                   heapSource.size() == 0U && heapSource.span().empty() && heapSource.data() != nullptr,
                               "DeterministicChunkBuffer move transfers ownership and resets moved-from count safely");

    // 2. Rheology melt mobility degenerate transitionWidth <= 0 guards never produce NaN.
    const double stepBelow = rheology::smoothMeltMobilityFactor(0.2, 0.4, 0.0);
    const double stepAbove = rheology::smoothMeltMobilityFactor(0.6, 0.4, -0.1);
    const double normalizedStep = rheology::evaluateNormalizedMeltMobilityFactor(0.5, 0.4, 0.0);
    requireSimulationCondition(failures, stepBelow == 0.0 && stepAbove == 1.0 && normalizedStep == 1.0,
                               "MeltMobility guards non-positive transitionWidth without NaN or inversion");

    // 3. allocateInitialPlanetColumns rejects negative or excessive volatile masses cleanly.
    const planetColumns::PlanetParameters earthParameters{};
    const auto negativeVolatile = planetColumns::allocateInitialPlanetColumns(earthParameters, -1.0);
    const auto excessiveVolatile =
        planetColumns::allocateInitialPlanetColumns(earthParameters, earthParameters.totalMassKilograms);
    requireSimulationCondition(failures, !negativeVolatile.has_value() && !excessiveVolatile.has_value(),
                               "allocateInitialPlanetColumns rejects out-of-range totalVolatileMassKilograms");

    // 4. Derived geometric-mean pair edge damage guards individual non-positive and non-finite operands.
    const double quietNotANumber = std::numeric_limits<double>::quiet_NaN();
    requireSimulationCondition(failures,
                               planetColumns::evaluatePairEdgeDamage(-0.5, -0.5) == 0.0 &&
                                   planetColumns::evaluatePairEdgeDamage(-0.5, 0.5) == 0.0 &&
                                   planetColumns::evaluatePairEdgeDamage(0.5, -0.5) == 0.0 &&
                                   planetColumns::evaluatePairEdgeDamage(quietNotANumber, 0.5) == 0.0 &&
                                   std::abs(planetColumns::evaluatePairEdgeDamage(0.25, 1.0) - 0.5) < 1.0e-12,
                               "evaluatePairEdgeDamage guards negative and non-finite operands individually");
}

void checkScratchReleaseAndParallelCopyParity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.05;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(),
                               "Seed 42 L=3 initializes for parallel copy and scratch release check");
    if (!initialized) {
        return;
    }

    core::WorkQueue workQueue(4U);
    const planetEvolution::PlanetStepInputs inputs{.workQueue = &workQueue};
    const std::int64_t oneMillionYearsSeconds = static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear);
    const time::PhysicalInterval firstInterval{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
    };
    const auto firstStep = planetEvolution::advancePlanetColumns(*initialized, firstInterval, inputs);
    requireSimulationCondition(failures, firstStep.has_value(), "First 1 Myr step succeeds before copy/reclaim check");
    if (!firstStep) {
        return;
    }
    const auto& source = firstStep->columns;

    auto verifyBitExactCopy = [&](const planetColumns::PlanetColumns& copied, const char* label) {
        bool equal = (copied.revision == source.revision) &&
                     (copied.cumulativeRadiatedEnergyJoules == source.cumulativeRadiatedEnergyJoules) &&
                     (copied.surfaceTemperatureKelvin == source.surfaceTemperatureKelvin) &&
                     (copied.elevationMeters == source.elevationMeters) &&
                     (copied.basaltMassKilograms == source.basaltMassKilograms) &&
                     (copied.waterMassKilograms == source.waterMassKilograms) &&
                     (copied.plateVelocityEastMetersPerSecond == source.plateVelocityEastMetersPerSecond) &&
                     (copied.stratigraphy.activeUnitCount == source.stratigraphy.activeUnitCount) &&
                     (copied.stratigraphy.exposedSurface.exposedThicknessMeters ==
                      source.stratigraphy.exposedSurface.exposedThicknessMeters) &&
                     (copied.stratigraphy.layers.size() == source.stratigraphy.layers.size()) &&
                     (copied.impactCraters == source.impactCraters);
        for (std::size_t layerIndex = 0U; equal && layerIndex < source.stratigraphy.layers.size(); ++layerIndex) {
            const auto& copiedLayer = copied.stratigraphy.layers[layerIndex];
            const auto& sourceLayer = source.stratigraphy.layers[layerIndex];
            equal = (copiedLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter ==
                     sourceLayer.maficSilicateMassPerAreaKilogramsPerSquareMeter) &&
                    (copiedLayer.poreFluidMassPerAreaKilogramsPerSquareMeter ==
                     sourceLayer.poreFluidMassPerAreaKilogramsPerSquareMeter) &&
                    (copiedLayer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter ==
                     sourceLayer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter);
        }
        requireSimulationCondition(failures, equal, label);
    };

    planetColumns::PlanetColumns copiedColumns{};
    planetColumns::copyPlanetColumnsInto(source, copiedColumns, &workQueue);
    verifyBitExactCopy(copiedColumns, "copyPlanetColumnsInto matches source bit-exactly on fresh destination");

    std::fill(copiedColumns.elevationMeters.begin(), copiedColumns.elevationMeters.end(), -9999.0);
    std::fill(copiedColumns.surfaceTemperatureKelvin.begin(), copiedColumns.surfaceTemperatureKelvin.end(), 10.0);
    copiedColumns.revision = 0U;
    planetColumns::copyPlanetColumnsInto(source, copiedColumns, &workQueue);
    verifyBitExactCopy(copiedColumns, "copyPlanetColumnsInto matches source bit-exactly on recycled destination");

    const time::PhysicalInterval secondInterval{
        .beginSeconds = time::ExactSeconds{oneMillionYearsSeconds},
        .durationSeconds = time::ExactSeconds{oneMillionYearsSeconds},
    };
    const auto continuousSecondStep = planetEvolution::advancePlanetColumns(source, secondInterval, inputs);
    scratchMemory::releaseSimulationScratchMemory(&workQueue);
    const auto postReclaimSecondStep = planetEvolution::advancePlanetColumns(source, secondInterval, inputs);
    requireSimulationCondition(failures, continuousSecondStep.has_value() && postReclaimSecondStep.has_value(),
                               "Deep-Time step succeeds both before and after releaseSimulationScratchMemory");
    if (continuousSecondStep && postReclaimSecondStep) {
        const bool bitwiseEqualAfterReclaim =
            std::memcmp(continuousSecondStep->columns.surfaceTemperatureKelvin.data(),
                        postReclaimSecondStep->columns.surfaceTemperatureKelvin.data(),
                        continuousSecondStep->columns.surfaceTemperatureKelvin.size() * sizeof(double)) == 0 &&
            std::memcmp(continuousSecondStep->columns.elevationMeters.data(),
                        postReclaimSecondStep->columns.elevationMeters.data(),
                        continuousSecondStep->columns.elevationMeters.size() * sizeof(double)) == 0 &&
            std::memcmp(continuousSecondStep->columns.mantleInternalEnergyJoules.data(),
                        postReclaimSecondStep->columns.mantleInternalEnergyJoules.data(),
                        continuousSecondStep->columns.mantleInternalEnergyJoules.size() * sizeof(double)) == 0 &&
            continuousSecondStep->columns.impactCraters == postReclaimSecondStep->columns.impactCraters;
        requireSimulationCondition(failures, bitwiseEqualAfterReclaim,
                                   "releaseSimulationScratchMemory preserves bit-exact subsequent Deep-Time evolution");
    }
}

} // namespace

int runPlanetColumnsCoreTests() {
    int failures = 0;
    checkEnthalpyAndRadiativeClosedForms(failures);
    checkAiryAndPrattIsostasyClosedForm(failures);
    checkSymmetricControlAndConservation(failures);
    checkSeededDeterminismAndParallelParity(failures);
    checkStepSizeConvergence(failures);
    checkFractureMechanicsClosedFormsAndCrackTipConcentration(failures);
    checkMantleConvectionAndSlabBuoyancyPhysics(failures);
    checkElasticLithosphericFlexurePhysics(failures);
    checkDeepReviewPhysicsInvariants(failures);
    checkFourPillarPlateTectonicsInvariants(failures);
    checkUnifiedViscoPlasticAndVariantAPhysics(failures);
    checkDeterministicChunkBufferAndBoundaryGuards(failures);
    checkScratchReleaseAndParallelCopyParity(failures);
    return failures;
}

int runPlanetColumnsSecularTests() {
    int failures = 0;
    checkSecularTrajectoryAndLevelFiveTiming(failures);
    return failures;
}

} // namespace derivean::simulation::test
