#include "SimulationTestSupport.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "column-thermal/fn/RadiativeEquilibrium.hpp"
#include "column-thermal/fn/RadiogenicHeat.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnEnthalpy.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/PlanetColumnBalance.hpp"
#include "planet-columns/fn/PlanetColumnInitialization.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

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
    auto columns = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, columns.has_value(), "Seed 0 L=1 initializes for isostasy check");
    if (!columns) {
        return;
    }

    // Add 35 km of felsic crust exclusively to column 0 while keeping lithosphere uniform.
    const double addedFelsicThicknessMeters = 35'000.0;
    const double columnZeroArea = columns->grid->cellAreasSquareMeters[0U];
    columns->felsicMassKilograms[0U] =
        planetColumns::referenceFelsicDensityKilogramsPerCubicMeter * columnZeroArea * addedFelsicThicknessMeters;
    planetColumns::computeColumnIsostasy(*columns);

    const double expectedContrastMeters = ((planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
                                            planetColumns::referenceFelsicDensityKilogramsPerCubicMeter) /
                                           planetColumns::referenceMantleDensityKilogramsPerCubicMeter) *
                                          addedFelsicThicknessMeters;
    const double observedContrastMeters = columns->elevationMeters[0U] - columns->elevationMeters[1U];
    requireSimulationNear(failures, "Airy felsic buoyancy contrast", observedContrastMeters, expectedContrastMeters,
                          1.0e-9, "m");
}

void checkSymmetricControlAndConservation(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 2U;
    parameters.mixingAmplitude = 0.0;
    auto state = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, state.has_value(), "Seed 0 L=2 initializes");
    if (!state) {
        return;
    }

    const auto initialBalance = planetColumns::computePlanetColumnBalance(*state);
    requireSimulationNear(failures, "initial total mass", initialBalance.totalMassKilograms,
                          parameters.totalMassKilograms, 1.0e-12 * parameters.totalMassKilograms, "kg");
    requireSimulationNear(failures, "symmetric initial elevation", initialBalance.maximumElevationMeters, 0.0, 1.0e-12,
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
    requireSimulationCondition(failures, state->solidificationTimeSeconds[0U] >= 0.0,
                               "Seed 0 magma ocean solidifies within 10 Myr");

    // Verify step verifier rejects artificial energy leak.
    auto corrupted = *state;
    corrupted.mantleInternalEnergyJoules[0U] += 1.0e25;
    const auto rejection = planetColumns::verifyPlanetColumnStep(*state, corrupted);
    requireSimulationCondition(failures, !rejection.has_value(),
                               "verifyPlanetColumnStep rejects unbudgeted energy injection");
}

void checkSeededDeterminismAndParallelParity(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 3U;
    parameters.mixingAmplitude = 0.05;
    auto initial = planetColumns::initializePlanetColumns(parameters);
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
}

void checkSecularTrajectoryAndLevelFiveTiming(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 5U;
    auto initialized = planetColumns::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "Seed 42 L=5 (10,242 columns) initializes");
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
        std::printf("  [L5 t=%6.1f Myr] Tsurf=[%6.1f..%6.1f] K | Tcrust=%6.1f K | Tmantle=%6.1f K | Tcore=%6.1f K | "
                    "Hlith=%5.1f km | q=%8.4f W/m^2 | melt=%.3f | step=%.2f ms\n",
                    elapsedMillionYears, balance.minimumSurfaceTemperatureKelvin,
                    balance.maximumSurfaceTemperatureKelvin, meanCrustTemperature / count,
                    meanMantleTemperature / count, state.core.temperatureKelvin,
                    (meanLithosphereMeters / count) / 1000.0, meanHeatFlux / count, meanMelt / count, stepMilliseconds);
    };

    reportState(0.0, 0.0);
    const double checkpointsMillionYears[] = {1.0, 2.0, 5.0, 10.0, 50.0, 100.0, 500.0, 1000.0, 2000.0, 4568.0};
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
            requireSimulationCondition(failures, result.has_value(), "Seed 42 L=5 secular cooling step succeeds");
            if (!result) {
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
                               "Seed 42 L=5 at 4.568 Gyr reaches terrestrial surface equilibrium while core stays hot");
}

void checkStepSizeConvergence(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 0U;
    parameters.subdivisionLevel = 1U;
    parameters.mixingAmplitude = 0.0;
    auto coarse = planetColumns::initializePlanetColumns(parameters);
    auto fine = planetColumns::initializePlanetColumns(parameters);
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
}

} // namespace

int runPlanetColumnsCoreTests() {
    int failures = 0;
    checkEnthalpyAndRadiativeClosedForms(failures);
    checkAiryAndPrattIsostasyClosedForm(failures);
    checkSymmetricControlAndConservation(failures);
    checkSeededDeterminismAndParallelParity(failures);
    checkStepSizeConvergence(failures);
    checkSecularTrajectoryAndLevelFiveTiming(failures);
    return failures;
}

} // namespace derivean::simulation::test
