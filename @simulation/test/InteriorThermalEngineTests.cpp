#include "interior/fn/InteriorThermalEngine.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

namespace derivean::simulation::test {

namespace {

int checkInteriorCondition(bool condition, const char* description) {
    if (condition) {
        std::printf("PASS: %s\n", description);
        return 0;
    }
    std::fprintf(stderr, "FAIL: %s\n", description);
    return 1;
}

double computeCoupledEnergyResidualJoules(
    const planet::PlanetState& state,
    const planet::PlanetDiagnostics& diagnostics
) noexcept {
    return (diagnostics.totalThermalEnergyJoules - state.initialTotalThermalEnergyJoules) +
           diagnostics.totalMantleEnergyDeltaJoules +
           diagnostics.totalRadiatedEnergyJoules -
           diagnostics.totalAbsorbedSolarEnergyJoules -
           diagnostics.totalRadiogenicEnergyJoules;
}

} // namespace

int runInteriorThermalEngineTests() {
    int failures = 0;
    constexpr double kSecondsPerYear = 365.25 * 86400.0;

    // 1. 4-isotope BSE radiogenic decay curve (Year-0 ~105 TW -> 4.568 Gyr ~20.9 TW) & semigroup exactness.
    {
        const interior::PlanetInteriorConfiguration config{};
        constexpr double earthSurfaceAreaSquareMeters = 4.0 * std::numbers::pi * 6371000.0 * 6371000.0;
        const double mantleMassKilograms =
            earthSurfaceAreaSquareMeters *
            config.mantleReferenceDensityKilogramsPerCubicMeter *
            config.mantleEffectiveThermalThicknessMeters;

        const double powerYear0Terawatts =
            mantleMassKilograms * interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(config, 0.0) * 1.0e-12;
        const double powerMidTerawatts =
            mantleMassKilograms *
            interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(config, 2.0e9 * kSecondsPerYear) * 1.0e-12;
        const double powerPresentTerawatts =
            mantleMassKilograms *
            interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(config, config.radiogenicReferenceAgeSeconds) *
            1.0e-12;

        const double integral1Gyr =
            interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(config, 0.0, 1.0e9 * kSecondsPerYear);
        double chunked10x100Myr = 0.0;
        for (int index = 0; index < 10; ++index) {
            chunked10x100Myr += interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(
                config, static_cast<double>(index) * 1.0e8 * kSecondsPerYear, 1.0e8 * kSecondsPerYear
            );
        }
        const double semigroupError = std::abs(integral1Gyr - chunked10x100Myr) / integral1Gyr;

        const double frameDeltaSeconds = 1.0 / 60.0;
        const double frameSpecificEnergy =
            interior::computeIntervalRadiogenicSpecificEnergyJoulesPerKilogram(config, 0.0, frameDeltaSeconds);
        const double linearFrameEstimate =
            interior::computeInstantaneousRadiogenicPowerWattsPerKilogram(config, 0.0) * frameDeltaSeconds;
        const double shortStepError = std::abs(frameSpecificEnergy - linearFrameEstimate) / linearFrameEstimate;

        failures += checkInteriorCondition(
            powerYear0Terawatts > 95.0 && powerYear0Terawatts < 115.0 &&
                powerMidTerawatts < powerYear0Terawatts &&
                powerPresentTerawatts > 19.5 && powerPresentTerawatts < 22.0 &&
                semigroupError < 1.0e-14 &&
                shortStepError < 1.0e-13,
            "Slice 4.1 (#93): 4-isotope BSE radiogenic decay (~105 TW -> ~20.9 TW) & closed-form integral semigroup exact (< 1e-14)"
        );
    }

    // 2. Coupled magma ocean -> solidifying crust growth (0 m -> ~25 m @ 10y -> ~790 m @ 10ky) & 5-term energy closure.
    {
        planet::PlanetConfiguration config{};
        config.targetCellSpacingKilometers = 880.0;
        config.lloydRelaxationIterations = 8U;
        config.randomSeed = 93ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            config.targetCellSpacingKilometers, config.planetRadiusMeters, config.lloydRelaxationIterations
        );
        planet::PlanetState state = planet::initializePlanetState(grid, config);
        const planet::PlanetDiagnostics diag0 = planet::computePlanetDiagnostics(grid, config, state);

        // Live 60 Hz steps on molten magma ocean.
        for (int step = 0; step < 60; ++step) {
            planet::advancePlanetContinuum(grid, config, state, 1.0 / 60.0);
        }
        const planet::PlanetDiagnostics diagLive = planet::computePlanetDiagnostics(grid, config, state);
        const double residualLiveVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(state, diagLive)) / state.initialTotalThermalEnergyJoules;

        // Jump +10 years: crust solidifies and grows to ~24-27 m with strong early Hadean geothermal flux.
        planet::advancePlanetRadiativeJump(grid, config, state, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag10y = planet::computePlanetDiagnostics(grid, config, state);
        const double residual10yVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(state, diag10y)) / state.initialTotalThermalEnergyJoules;

        // Jump +100 years: thicker insulating crust lowers geothermal flux monotonically.
        planet::advancePlanetRadiativeJump(grid, config, state, 90.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag100y = planet::computePlanetDiagnostics(grid, config, state);
        const double residual100yVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(state, diag100y)) / state.initialTotalThermalEnergyJoules;

        // Analytical Stefan crust growth at 10 kyr (~794 m) and mature Earth lithosphere equilibrium (~47.8 km, ~0.08 W/m^2).
        const double crust10kyMeters = interior::advanceCrustThicknessMeters(
            config.interiorConfiguration, 0.0, 2250.0, 300.0, 1.0, 10000.0 * kSecondsPerYear
        );
        const double matureEarthCrustMeters = interior::computeConvectiveEquilibriumCrustThicknessMeters(
            config.interiorConfiguration, 1600.0, 288.0
        );
        const double matureEarthFlux = interior::computeInstantaneousGeothermalFluxWattsPerSquareMeter(
            config.interiorConfiguration, 1600.0, 288.0, matureEarthCrustMeters
        );

        failures += checkInteriorCondition(
            diag0.meanCrustThicknessMeters == 0.0 &&
                diagLive.totalRadiogenicEnergyJoules > 0.0 &&
                std::abs(diagLive.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residualLiveVsSurface < 1.0e-11 &&
                diag10y.meanCrustThicknessMeters > 20.0 && diag10y.meanCrustThicknessMeters < 30.0 &&
                diag10y.meanBasalGeothermalFluxWattsPerSquareMeter > 10.0 &&
                diag100y.meanCrustThicknessMeters > 70.0 && diag100y.meanCrustThicknessMeters < 88.0 &&
                diag100y.meanBasalGeothermalFluxWattsPerSquareMeter < diag10y.meanBasalGeothermalFluxWattsPerSquareMeter &&
                std::abs(diag10y.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residual10yVsSurface < 1.0e-11 &&
                std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residual100yVsSurface < 1.0e-11 &&
                crust10kyMeters > 750.0 && crust10kyMeters < 840.0 &&
                matureEarthCrustMeters > 42000.0 && matureEarthCrustMeters < 54000.0 &&
                matureEarthFlux > 0.075 && matureEarthFlux < 0.088,
            "Slice 4.1 (#93): Coupled magma ocean crust growth (0 -> ~25 m -> ~80 m -> ~794 m -> ~48 km eq) & 5-term energy closure (< 1e-13)"
        );
    }

    // 3. Insulated radiogenic mantle warming + canonical step invariance (1x+10y == 10x+1y).
    {
        planet::PlanetConfiguration insulatedConfig{};
        insulatedConfig.targetCellSpacingKilometers = 880.0;
        insulatedConfig.lloydRelaxationIterations = 8U;
        insulatedConfig.enableRadiativeCoolingToSpace = false;
        insulatedConfig.initialWaveAmplitudeMeters = 0.0;
        insulatedConfig.initialTemperatureAnomalyKelvin = 0.0;
        insulatedConfig.initialMeanTemperatureKelvin = 1200.0;
        insulatedConfig.interiorConfiguration.initialCrustThicknessMeters = 1000.0;

        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            insulatedConfig.targetCellSpacingKilometers,
            insulatedConfig.planetRadiusMeters,
            insulatedConfig.lloydRelaxationIterations
        );
        planet::PlanetState stateSingle = planet::initializePlanetState(grid, insulatedConfig);
        planet::PlanetState stateChunked = stateSingle;

        planet::advancePlanetRadiativeJump(grid, insulatedConfig, stateSingle, 10.0 * kSecondsPerYear);
        for (int year = 0; year < 10; ++year) {
            planet::advancePlanetRadiativeJump(grid, insulatedConfig, stateChunked, kSecondsPerYear);
        }

        const planet::PlanetDiagnostics diagSingle = planet::computePlanetDiagnostics(grid, insulatedConfig, stateSingle);
        const planet::PlanetDiagnostics diagChunked = planet::computePlanetDiagnostics(grid, insulatedConfig, stateChunked);
        const double tempDiff = std::abs(diagSingle.meanTemperatureKelvin - diagChunked.meanTemperatureKelvin);
        const double mantleDiff =
            std::abs(diagSingle.meanMantleTemperatureKelvin - diagChunked.meanMantleTemperatureKelvin);
        const double crustDiff = std::abs(diagSingle.meanCrustThicknessMeters - diagChunked.meanCrustThicknessMeters);
        const double residualVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(stateSingle, diagSingle)) /
            stateSingle.initialTotalThermalEnergyJoules;

        failures += checkInteriorCondition(
            diagSingle.meanTemperatureKelvin > 1200.0 &&
                diagSingle.totalRadiogenicEnergyJoules > 0.0 &&
                diagSingle.totalRadiatedEnergyJoules == 0.0 &&
                tempDiff < 1.0e-12 &&
                mantleDiff < 1.0e-12 &&
                crustDiff < 1.0e-12 &&
                std::abs(diagSingle.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residualVsSurface < 1.0e-11,
            "Slice 4.1 (#93): Insulated geothermal transfer warms cold crust & 1x(+10y) matches 10x(+1y) to < 1e-12"
        );
    }

    return failures;
}

} // namespace derivean::simulation::test
