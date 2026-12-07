// Cohesive CPU FP64 unit tests for Slice 4.1 (#93) radiogenic/crust engine, Slice 4.2b (#106) emergent 2-layer Rayleigh-Benard plumes, and Slice 4.3 (#95) 3-layer separation, differentiation, crust age, Airy isostasy, conserved mantle felsic reservoir & A/B physics toggles (1132 lines).
#include "interior/fn/CrustalDifferentiationAndIsostasy.hpp"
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
        config.interiorConfiguration.enableMantleConvectionAndPlumes = false;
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

        // Analytical Stefan crust growth at 10 kyr (~794 m) beneath ambient upper asthenosphere (1850 K)
        // and mature Earth lithosphere equilibrium (~47.2 km, ~0.082 W/m^2) at 1600 K.
        const double ambientUpperMantleTempK =
            interior::computeUpperMantleInitialReferenceTemperatureKelvin(config.interiorConfiguration);
        const double crust10kyMeters = interior::advanceCrustThicknessMeters(
            config.interiorConfiguration, 0.0, ambientUpperMantleTempK, 300.0, 1.0, 10000.0 * kSecondsPerYear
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

    // 4. Slice 4.2b (#106): Zero seeded Gaussian blobs at t=0 (only tiny post-Theia RMS=7 K fluctuations around
    //    1850 K upper asthenosphere with exact 2250.00 K BSE mass-weighted mean), organically self-nucleating
    //    into persistent volcanic hotspots with local crustal thinning across +10y -> +100y.
    {
        planet::PlanetConfiguration configA{};
        configA.targetCellSpacingKilometers = 440.0;
        configA.lloydRelaxationIterations = 8U;
        configA.randomSeed = 94ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            configA.targetCellSpacingKilometers, configA.planetRadiusMeters, configA.lloydRelaxationIterations
        );

        planet::PlanetState stateA1 = planet::initializePlanetState(grid, configA);
        planet::PlanetState stateA2 = planet::initializePlanetState(grid, configA);
        planet::PlanetConfiguration configB = configA;
        configB.randomSeed = 194ULL;
        planet::PlanetState stateB = planet::initializePlanetState(grid, configB);

        const planet::PlanetDiagnostics diag0 = planet::computePlanetDiagnostics(grid, configA, stateA1);
        const bool sameSeedIdentical =
            (stateA1.mantleTemperatureDeltaKelvin == stateA2.mantleTemperatureDeltaKelvin) &&
            (stateA1.lowerMantleTemperatureDeltaKelvin == stateA2.lowerMantleTemperatureDeltaKelvin);
        const bool diffSeedDistinct = (stateA1.mantleTemperatureDeltaKelvin != stateB.mantleTemperatureDeltaKelvin);
        const double zeroMeanError =
            std::abs(diag0.meanMantleTemperatureKelvin - configA.interiorConfiguration.initialMantlePotentialTemperatureKelvin);
        const double initialUpperSpreadK = diag0.maximumMantleTemperatureKelvin - diag0.minimumMantleTemperatureKelvin;

        planet::advancePlanetRadiativeJump(grid, configA, stateA1, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag10y = planet::computePlanetDiagnostics(grid, configA, stateA1);
        planet::advancePlanetRadiativeJump(grid, configA, stateA1, 90.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag100y = planet::computePlanetDiagnostics(grid, configA, stateA1);
        const double residual100yVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(stateA1, diag100y)) / stateA1.initialTotalThermalEnergyJoules;

        const bool emergentOk =
            sameSeedIdentical && diffSeedDistinct &&
            zeroMeanError < 1.0e-12 &&
            !configA.interiorConfiguration.enableSeededPlumeFallback &&
            configA.interiorConfiguration.initialMantlePlumeCount == 0U &&
            initialUpperSpreadK > 10.0 && initialUpperSpreadK < 80.0 &&
            diag0.maximumMantleTemperatureKelvin < configA.interiorConfiguration.plumeHeatPipeThresholdTemperatureKelvin &&
            diag100y.maximumMantleTemperatureKelvin > 2180.0 &&
            diag100y.maximumTemperatureKelvin > 1400.0 &&
            diag100y.minimumTemperatureKelvin < 350.0 &&
            diag100y.minimumCrustThicknessMeters < 5.0 &&
            diag100y.maximumCrustThicknessMeters > 70.0 &&
            std::abs(diag10y.relativeEnergyBudgetDrift) < 1.0e-13 &&
            std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-13 &&
            residual100yVsSurface < 1.0e-11;
        if (!emergentOk) {
            std::fprintf(
                stderr,
                "  [diag #106 emergent CPU] t0(Tm=%.1f..%.1f mean=%.3f spread=%.1f) y100(Ts=%.1f..%.1f Tm=%.1f..%.1f crust=%.2f..%.1f drift=%.2e)\n",
                diag0.minimumMantleTemperatureKelvin, diag0.maximumMantleTemperatureKelvin,
                diag0.meanMantleTemperatureKelvin, initialUpperSpreadK,
                diag100y.minimumTemperatureKelvin, diag100y.maximumTemperatureKelvin,
                diag100y.minimumMantleTemperatureKelvin, diag100y.maximumMantleTemperatureKelvin,
                diag100y.minimumCrustThicknessMeters, diag100y.maximumCrustThicknessMeters,
                diag100y.relativeEnergyBudgetDrift
            );
        }
        failures += checkInteriorCondition(
            emergentOk,
            "Slice 4.2b (#106): Zero seeded blobs at t=0 -> emergent Rayleigh-Benard plumes self-nucleate & sustain hot thin-crust provinces (+100y, < 1e-13 closure)"
        );
    }

    // 5. Slice 4.2b (#106): Pure conservative SCVT lateral upper-mantle diffusion narrows contrast with zero energy drift.
    {
        planet::PlanetConfiguration diffConfig{};
        diffConfig.targetCellSpacingKilometers = 440.0;
        diffConfig.lloydRelaxationIterations = 8U;
        diffConfig.randomSeed = 94ULL;
        diffConfig.enableRadiativeCoolingToSpace = false;
        diffConfig.interiorConfiguration.enableRadiogenicDecay = false;
        diffConfig.interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        diffConfig.interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        diffConfig.interiorConfiguration.rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 0.0;
        diffConfig.interiorConfiguration.upperMantleLateralDiffusivitySquareMetersPerSecond = 250.0;
        diffConfig.interiorConfiguration.lowerMantleLateralDiffusivitySquareMetersPerSecond = 0.0;
        diffConfig.interiorConfiguration.broadInhibitionDiffusivitySquareMetersPerSecond = 0.0;

        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            diffConfig.targetCellSpacingKilometers, diffConfig.planetRadiusMeters, diffConfig.lloydRelaxationIterations
        );
        planet::PlanetState diffState = planet::initializePlanetState(grid, diffConfig);
        const planet::PlanetDiagnostics before = planet::computePlanetDiagnostics(grid, diffConfig, diffState);
        const double spanBefore = before.maximumMantleTemperatureKelvin - before.minimumMantleTemperatureKelvin;

        planet::advancePlanetRadiativeJump(grid, diffConfig, diffState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics after = planet::computePlanetDiagnostics(grid, diffConfig, diffState);
        const double spanAfter = after.maximumMantleTemperatureKelvin - after.minimumMantleTemperatureKelvin;
        const double mantleEnergyRelDrift =
            std::abs(after.totalMantleEnergyDeltaJoules) / diffState.initialTotalMantleEnergyJoules;

        failures += checkInteriorCondition(
            spanAfter < spanBefore * 0.98 &&
                after.minimumMantleTemperatureKelvin > before.minimumMantleTemperatureKelvin &&
                after.maximumMantleTemperatureKelvin < before.maximumMantleTemperatureKelvin &&
                mantleEnergyRelDrift < 1.0e-14 &&
                std::abs(after.relativeEnergyBudgetDrift) < 1.0e-14,
            "Slice 4.2b (#106): Conservative SCVT lateral mantle diffusion satisfies maximum principle & < 1e-14 conservation"
        );
    }

    // 6. Slice 4.2b (#106): Self-nucleated Rayleigh-Benard plumes (zero Gaussian blobs) actively remelt pre-solidified
    //    1100 K, 20 m Peridotite crust into mobile magma (> 1400 K, crust < 5 m) while cold regions thicken (> 30 m).
    {
        planet::PlanetConfiguration remeltConfig{};
        remeltConfig.targetCellSpacingKilometers = 440.0;
        remeltConfig.lloydRelaxationIterations = 8U;
        remeltConfig.randomSeed = 94ULL;
        remeltConfig.initialWaveAmplitudeMeters = 0.0;
        remeltConfig.initialTemperatureAnomalyKelvin = 0.0;
        remeltConfig.initialMeanTemperatureKelvin = 1100.0;
        remeltConfig.interiorConfiguration.initialCrustThicknessMeters = 20.0;

        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            remeltConfig.targetCellSpacingKilometers, remeltConfig.planetRadiusMeters, remeltConfig.lloydRelaxationIterations
        );
        planet::PlanetState remeltState = planet::initializePlanetState(grid, remeltConfig);
        planet::advancePlanetRadiativeJump(grid, remeltConfig, remeltState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag = planet::computePlanetDiagnostics(grid, remeltConfig, remeltState);

        bool foundRemeltedPlumeCell = false;
        bool foundFrozenColdCell = false;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            if (remeltState.temperatureKelvin[i] > 1400.0 &&
                remeltState.solidFraction[i] < 0.99 &&
                remeltState.crustThicknessMeters[i] < 5.0) {
                foundRemeltedPlumeCell = true;
            }
            if (remeltState.temperatureKelvin[i] < 600.0 &&
                remeltState.solidFraction[i] >= 0.999 &&
                remeltState.crustThicknessMeters[i] > 50.0) {
                foundFrozenColdCell = true;
            }
        }
        const double residualVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(remeltState, diag)) / remeltState.initialTotalThermalEnergyJoules;

        if (!foundRemeltedPlumeCell || !foundFrozenColdCell) {
            std::fprintf(
                stderr,
                "  [diag #106 remelt CPU] remelted=%d cold=%d maxT=%.1f minCrust=%.2f maxCrust=%.1f maxTm=%.1f\n",
                foundRemeltedPlumeCell ? 1 : 0, foundFrozenColdCell ? 1 : 0,
                diag.maximumTemperatureKelvin, diag.minimumCrustThicknessMeters,
                diag.maximumCrustThicknessMeters, diag.maximumMantleTemperatureKelvin
            );
        }
        failures += checkInteriorCondition(
            foundRemeltedPlumeCell && foundFrozenColdCell &&
                std::abs(diag.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residualVsSurface < 1.0e-11,
            "Slice 4.2b (#106): Emergent Rayleigh-Benard plumes remelt pre-solidified 1100 K / 20 m crust (> 1400 K, < 5 m) while cold crust thickens"
        );
    }

    // 7. Regression (#93 review): Liquid Water at 280 K must NEVER melt underlying silicate rock crust.
    //    (a) Isothermal 280 K Water + 280 K mantle + 20 m crust -> stays 20.0 m at 280 K, 0 W/m^2 over +10y.
    //    (b) 280 K Water + 2250 K mantle + 20 m crust -> silicate crust THICKENS (> 30 m) rather than melting to 0 m.
    {
        planet::PlanetConfiguration waterIsoConfig{};
        waterIsoConfig.targetCellSpacingKilometers = 880.0;
        waterIsoConfig.lloydRelaxationIterations = 8U;
        waterIsoConfig.randomSeed = 93ULL;
        waterIsoConfig.primaryFluidMaterial = material::MaterialIdentifier::Water;
        waterIsoConfig.referenceFluidDepthMeters = 50.0;
        waterIsoConfig.initialWaveAmplitudeMeters = 0.0;
        waterIsoConfig.initialTemperatureAnomalyKelvin = 0.0;
        waterIsoConfig.initialMeanTemperatureKelvin = 280.0;
        waterIsoConfig.enableRadiativeCoolingToSpace = false;
        waterIsoConfig.astronomyConfiguration.enableSolarInsolation = false;
        waterIsoConfig.interiorConfiguration.enableRadiogenicDecay = false;
        waterIsoConfig.interiorConfiguration.enableMantleConvectionAndPlumes = false;
        waterIsoConfig.interiorConfiguration.initialMantlePotentialTemperatureKelvin = 280.0;
        waterIsoConfig.interiorConfiguration.initialCrustThicknessMeters = 20.0;

        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            waterIsoConfig.targetCellSpacingKilometers,
            waterIsoConfig.planetRadiusMeters,
            waterIsoConfig.lloydRelaxationIterations
        );
        planet::PlanetState isoState = planet::initializePlanetState(grid, waterIsoConfig);
        planet::advancePlanetRadiativeJump(grid, waterIsoConfig, isoState, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics isoDiag = planet::computePlanetDiagnostics(grid, waterIsoConfig, isoState);

        planet::PlanetConfiguration waterHotMantleConfig = waterIsoConfig;
        waterHotMantleConfig.interiorConfiguration.initialMantlePotentialTemperatureKelvin = 2250.0;
        planet::PlanetState hotMantleState = planet::initializePlanetState(grid, waterHotMantleConfig);
        planet::advancePlanetRadiativeJump(grid, waterHotMantleConfig, hotMantleState, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics hotMantleDiag =
            planet::computePlanetDiagnostics(grid, waterHotMantleConfig, hotMantleState);

        const bool waterCrustOk =
            std::abs(isoDiag.meanCrustThicknessMeters - 20.0) < 1.0e-12 &&
            std::abs(isoDiag.meanTemperatureKelvin - 280.0) < 1.0e-12 &&
            std::abs(isoDiag.meanBasalGeothermalFluxWattsPerSquareMeter) < 1.0e-12 &&
            hotMantleDiag.meanCrustThicknessMeters > 30.0 &&
            hotMantleDiag.meanCrustThicknessMeters < 35.0 &&
            hotMantleDiag.meanTemperatureKelvin > 280.0 &&
            std::abs(hotMantleDiag.relativeEnergyBudgetDrift) < 1.0e-13;
        if (!waterCrustOk) {
            std::fprintf(
                stderr,
                "  [diag #93 water] iso(crust=%.6f T=%.6f flux=%.3e) hot(crust=%.6f T=%.6f drift=%+.3e)\n",
                isoDiag.meanCrustThicknessMeters,
                isoDiag.meanTemperatureKelvin,
                isoDiag.meanBasalGeothermalFluxWattsPerSquareMeter,
                hotMantleDiag.meanCrustThicknessMeters,
                hotMantleDiag.meanTemperatureKelvin,
                hotMantleDiag.relativeEnergyBudgetDrift
            );
        }
        failures += checkInteriorCondition(
            waterCrustOk,
            "Slice 4.1 (#93 review): Liquid 280 K Water preserves 20 m silicate crust at zero flux and thickens it (> 30 m) over 2250 K mantle"
        );
    }

    // 8. Multi-seed multi-kyr emergent convection (#106): Seeds 42 (+100/+500/+2000y), 94 & 194 (+100/+500y)
    //    organically self-nucleate localized glowing (> 1400 K), partially molten (sf < 0.999), thin-crust (< 5 m)
    //    volcanic hotspots (not a global magma flood: molten fraction <= 15%) while cold crust thickens with
    //    exact < 1e-13 5-term energy closure.
    {
        planet::PlanetConfiguration baseConfig{};
        baseConfig.targetCellSpacingKilometers = 440.0;
        baseConfig.lloydRelaxationIterations = 8U;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            baseConfig.targetCellSpacingKilometers, baseConfig.planetRadiusMeters, baseConfig.lloydRelaxationIterations
        );

        const std::uint64_t testSeeds[3] = {42ULL, 94ULL, 194ULL};
        bool allSeedsEmergentAndPersistent = true;
        for (std::uint64_t seed : testSeeds) {
            planet::PlanetConfiguration prodConfig = baseConfig;
            prodConfig.randomSeed = seed;
            planet::PlanetState state = planet::initializePlanetState(grid, prodConfig);

            const double targetYears[3] = {100.0, 500.0, 2000.0};
            const int horizonCount = (seed == 42ULL) ? 3 : 2;
            double elapsedYears = 0.0;
            for (int horizonIdx = 0; horizonIdx < horizonCount; ++horizonIdx) {
                const double targetYear = targetYears[horizonIdx];
                planet::advancePlanetRadiativeJump(grid, prodConfig, state, (targetYear - elapsedYears) * kSecondsPerYear);
                elapsedYears = targetYear;
                const planet::PlanetDiagnostics diag = planet::computePlanetDiagnostics(grid, prodConfig, state);
                std::uint32_t moltenCount = 0U;
                std::uint32_t thinHotspotCount = 0U;
                std::uint32_t coldSolidCount = 0U;
                for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
                    if (state.solidFraction[i] < 0.999) {
                        ++moltenCount;
                    }
                    if (state.temperatureKelvin[i] > 1400.0 && state.solidFraction[i] < 0.999 &&
                        state.crustThicknessMeters[i] < 5.0) {
                        ++thinHotspotCount;
                    }
                    if (state.temperatureKelvin[i] < 500.0 && state.solidFraction[i] >= 0.999 &&
                        state.crustThicknessMeters[i] > (targetYear >= 2000.0 ? 300.0 : 60.0)) {
                        ++coldSolidCount;
                    }
                }
                const double moltenFraction =
                    static_cast<double>(moltenCount) / static_cast<double>(grid.totalCellCount);
                if (thinHotspotCount == 0U ||
                    moltenFraction > 0.15 ||
                    coldSolidCount < grid.totalCellCount / 2U ||
                    std::abs(diag.relativeEnergyBudgetDrift) >= 1.0e-13) {
                    std::fprintf(
                        stderr,
                        "  [diag #106 multi-seed CPU seed=%llu y=%.0f] hotspots=%u molten=%.1f%% coldSolid=%u/%u Ts=%.1f..%.1f crust=%.2f..%.1f drift=%.2e\n",
                        static_cast<unsigned long long>(seed),
                        targetYear,
                        thinHotspotCount,
                        100.0 * moltenFraction,
                        coldSolidCount,
                        grid.totalCellCount,
                        diag.minimumTemperatureKelvin,
                        diag.maximumTemperatureKelvin,
                        diag.minimumCrustThicknessMeters,
                        diag.maximumCrustThicknessMeters,
                        diag.relativeEnergyBudgetDrift
                    );
                    allSeedsEmergentAndPersistent = false;
                }
            }
        }
        failures += checkInteriorCondition(
            allSeedsEmergentAndPersistent,
            "Slice 4.2b (#106): Seeds 42/94/194 organically self-nucleate & sustain localized thin-crust molten hotspots across +100/+500/+2000y (< 1e-13 closure)"
        );
    }

    // 9. Regression (#94 review P1 #2): Crustal basal thermal erosion must be continuous and rate-bounded
    //    across the exact d_eq = 0 boundary (no discontinuous jump when equilibrium thickness crosses zero).
    {
        const interior::PlanetInteriorConfiguration cfg{};
        constexpr double kMonthSeconds = (365.25 * 86400.0) / 12.0;
        constexpr double kSurfaceTempK = 1100.0;
        constexpr double kInitialCrustMeters = 100.0;

        // Binary-search exact mantle temperature where active equilibrium thickness hits 0 m at d = 100 m.
        auto computeActiveEqMeters = [&](double mantleTempK) {
            const double dT = std::max(mantleTempK - kSurfaceTempK, 1.0);
            const double bl = interior::computeEffectiveBoundaryLayerThicknessMeters(cfg, mantleTempK);
            const double qPipe =
                interior::computePlumeHeatPipeConductanceWattsPerSquareMeterKelvin(cfg, mantleTempK, kInitialCrustMeters) * dT;
            const double qConv =
                cfg.convectiveReferenceHeatFluxWattsPerSquareMeter *
                std::pow(dT / (cfg.convectiveReferenceTemperatureKelvin - 300.0), cfg.convectiveNusseltExponent);
            return (cfg.crustThermalConductivityWattsPerMeterKelvin * dT) / (qConv + qPipe) - bl;
        };
        double tLow = cfg.plumeHeatPipeThresholdTemperatureKelvin;
        double tHigh = cfg.plumeHeatPipeThresholdTemperatureKelvin + 40.0;
        for (int iter = 0; iter < 50; ++iter) {
            const double tMid = 0.5 * (tLow + tHigh);
            if (computeActiveEqMeters(tMid) > 0.0) {
                tLow = tMid;
            } else {
                tHigh = tMid;
            }
        }
        const double tBelowZeroEq = tLow - 1.0e-3;  // d_eq slightly > 0
        const double tAboveZeroEq = tHigh + 1.0e-3; // d_eq clamped to 0

        const double crustBelow = interior::advanceCrustThicknessMeters(
            cfg, kInitialCrustMeters, tBelowZeroEq, kSurfaceTempK, 1.0, kMonthSeconds
        );
        const double crustAbove = interior::advanceCrustThicknessMeters(
            cfg, kInitialCrustMeters, tAboveZeroEq, kSurfaceTempK, 1.0, kMonthSeconds
        );
        const bool continuousAcrossZeroEq =
            computeActiveEqMeters(tBelowZeroEq) > 0.0 &&
            computeActiveEqMeters(tAboveZeroEq) < 0.0 &&
            crustBelow > 99.0 && crustBelow < 100.0 &&
            crustAbove > 99.0 && crustAbove < 100.0 &&
            crustAbove <= crustBelow &&
            std::abs(crustBelow - crustAbove) < 1.0e-2;
        if (!continuousAcrossZeroEq) {
            std::fprintf(
                stderr,
                "  [diag #94 P1 #2 CPU] tBelow=%.6f (d_eq=%.4f -> d=%.6f m) | tAbove=%.6f (d_eq=%.4f -> d=%.6f m)\n",
                tBelowZeroEq, computeActiveEqMeters(tBelowZeroEq), crustBelow,
                tAboveZeroEq, computeActiveEqMeters(tAboveZeroEq), crustAbove
            );
        }
        failures += checkInteriorCondition(
            continuousAcrossZeroEq,
            "Slice 4.2 (#94 review P1 #2): Basal crust erosion is smooth, monotonic, and rate-bounded across d_eq = 0"
        );
    }

    // 10. Regression (#106 review P1): True Rayleigh-Benard buoyancy vanishes at g = 0 and linearly amplifies
    //     small sub-threshold perturbations (RMS = 3.5 K -> zero dead-zone cutoff) into localized molten hotspots.
    {
        planet::PlanetConfiguration baseConfig{};
        baseConfig.targetCellSpacingKilometers = 440.0;
        baseConfig.lloydRelaxationIterations = 8U;
        baseConfig.randomSeed = 42ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            baseConfig.targetCellSpacingKilometers, baseConfig.planetRadiusMeters, baseConfig.lloydRelaxationIterations
        );

        // (a) Zero gravity (g = 0): Ra_loc == 0 <= Ra_c -> zero buoyant upwelling, zero hotspots, zero vertical exchange.
        planet::PlanetConfiguration zeroGConfig = baseConfig;
        zeroGConfig.surfaceGravityMetersPerSecondSquared = 0.0;
        planet::PlanetState zeroGState = planet::initializePlanetState(grid, zeroGConfig);
        planet::advancePlanetRadiativeJump(grid, zeroGConfig, zeroGState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics zeroGDiag = planet::computePlanetDiagnostics(grid, zeroGConfig, zeroGState);
        std::size_t zeroGHotspots = 0U;
        double zeroGMaxUpperDelta = -1.0e30;
        for (std::size_t i = 0U; i < grid.totalCellCount; ++i) {
            if (zeroGState.temperatureKelvin[i] > 1400.0) {
                ++zeroGHotspots;
            }
            zeroGMaxUpperDelta = std::max(zeroGMaxUpperDelta, zeroGState.mantleTemperatureDeltaKelvin[i]);
        }

        // (b) Small perturbation (RMS = 3.5 K, half of default): no dead-zone cutoff -> linearly amplifies
        //     under supercritical Ra_loc > Ra_c into localized molten thin-crust hotspots by +100y while cold crust thickens.
        planet::PlanetConfiguration smallPertConfig = baseConfig;
        smallPertConfig.interiorConfiguration.initialMantlePerturbationRmsKelvin = 3.5;
        planet::PlanetState smallPertState = planet::initializePlanetState(grid, smallPertConfig);
        planet::advancePlanetRadiativeJump(grid, smallPertConfig, smallPertState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics smallPertDiag =
            planet::computePlanetDiagnostics(grid, smallPertConfig, smallPertState);
        std::size_t smallPertHotspots = 0U;
        std::size_t smallPertColdSolid = 0U;
        for (std::size_t i = 0U; i < grid.totalCellCount; ++i) {
            if (smallPertState.temperatureKelvin[i] > 1400.0 &&
                smallPertState.solidFraction[i] < 0.999 &&
                smallPertState.crustThicknessMeters[i] < 5.0) {
                ++smallPertHotspots;
            }
            if (smallPertState.solidFraction[i] > 0.999 && smallPertState.crustThicknessMeters[i] > 60.0) {
                ++smallPertColdSolid;
            }
        }
        const double smallPertMoltenFraction =
            static_cast<double>(smallPertHotspots) / static_cast<double>(grid.totalCellCount);

        const bool reviewP1Passed =
            (zeroGHotspots == 0U) &&
            (zeroGDiag.maximumTemperatureKelvin < 400.0) &&
            (zeroGMaxUpperDelta < -300.0) &&
            (std::abs(zeroGDiag.relativeEnergyBudgetDrift) < 1.0e-13) &&
            (smallPertHotspots >= 1U) &&
            (smallPertMoltenFraction <= 0.20) &&
            (smallPertColdSolid > grid.totalCellCount / 2U) &&
            (smallPertDiag.maximumTemperatureKelvin > 1400.0) &&
            (smallPertDiag.minimumCrustThicknessMeters < 5.0) &&
            (smallPertDiag.maximumCrustThicknessMeters > 70.0) &&
            (std::abs(smallPertDiag.relativeEnergyBudgetDrift) < 1.0e-13);

        if (!reviewP1Passed) {
            std::fprintf(
                stderr,
                "  [diag #106 review P1 CPU] zeroG(hot=%zu maxT=%.2f K maxTu=%.2f K drift=%.2e) | rms3.5K(hot=%zu molten=%.1f%% cold=%zu/%u maxT=%.1f K crust=%.2f..%.2f m drift=%.2e)\n",
                zeroGHotspots, zeroGDiag.maximumTemperatureKelvin, zeroGMaxUpperDelta, zeroGDiag.relativeEnergyBudgetDrift,
                smallPertHotspots, 100.0 * smallPertMoltenFraction, smallPertColdSolid, grid.totalCellCount,
                smallPertDiag.maximumTemperatureKelvin, smallPertDiag.minimumCrustThicknessMeters,
                smallPertDiag.maximumCrustThicknessMeters, smallPertDiag.relativeEnergyBudgetDrift
            );
        }
        failures += checkInteriorCondition(
            reviewP1Passed,
            "Slice 4.2b (#106 review P1): Zero-g suppresses buoyancy (0 hotspots) & small 3.5 K perturbation self-nucleates localized molten plumes (+100y)"
        );
    }

    // 10. Slice 4.3 (#95): Explicit 3-layer separation (Chemical Crust / Mechanical Lithosphere / Asthenosphere),
    //     emergent differentiation (Peridotite -> Basalt -> Granite), crust age vs resurfacing, and Airy + thermal
    //     isostatic topography with exact < 1e-13 mass & 5-term energy closure across +100y and +2000y.
    {
        planet::PlanetConfiguration config{};
        config.targetCellSpacingKilometers = 440.0;
        config.lloydRelaxationIterations = 8U;
        config.randomSeed = 42ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            config.targetCellSpacingKilometers, config.planetRadiusMeters, config.lloydRelaxationIterations
        );
        planet::PlanetState state = planet::initializePlanetState(grid, config);

        planet::advancePlanetRadiativeJump(grid, config, state, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag100y = planet::computePlanetDiagnostics(grid, config, state);

        planet::advancePlanetRadiativeJump(grid, config, state, 1900.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag2000y = planet::computePlanetDiagnostics(grid, config, state);

        std::size_t basaltCells = 0U;
        std::size_t graniteCells = 0U;
        std::size_t distinctLithosphereCells = 0U;
        double minAsthVis = 1.0e9;
        double maxAsthVis = -1.0e9;
        double minCrustDensity = 1.0e9;
        double maxCrustDensity = -1.0e9;
        double minCrustAge = 1.0e30;
        double maxCrustAge = 0.0;
        for (std::size_t i = 0U; i < grid.totalCellCount; ++i) {
            if (state.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Basalt) {
                ++basaltCells;
            } else if (state.cellMaterialIdentifiers[i] == material::MaterialIdentifier::Granite) {
                ++graniteCells;
            }
            if (state.lithosphereThicknessMeters[i] > state.chemicalCrustThicknessMeters[i] + 10.0) {
                ++distinctLithosphereCells;
            }
            minAsthVis = std::min(minAsthVis, state.asthenosphereLog10ViscosityPascalSeconds[i]);
            maxAsthVis = std::max(maxAsthVis, state.asthenosphereLog10ViscosityPascalSeconds[i]);
            minCrustDensity = std::min(minCrustDensity, state.crustBulkDensityKilogramsPerCubicMeter[i]);
            maxCrustDensity = std::max(maxCrustDensity, state.crustBulkDensityKilogramsPerCubicMeter[i]);
            minCrustAge = std::min(minCrustAge, state.crustAgeSeconds[i]);
            maxCrustAge = std::max(maxCrustAge, state.crustAgeSeconds[i]);
        }

        const double relief100y = diag100y.maximumBedrockElevationMeters - diag100y.minimumBedrockElevationMeters;
        const double relief2000y = diag2000y.maximumBedrockElevationMeters - diag2000y.minimumBedrockElevationMeters;
        const bool slice43Passed =
            (relief100y > 900.0) &&
            (relief2000y > 1800.0) &&
            (diag2000y.maximumChemicalCrustThicknessMeters > 4000.0) &&
            (diag2000y.maximumCrustFelsicFraction >= 0.70) &&
            (distinctLithosphereCells > grid.totalCellCount / 4U) &&
            (minAsthVis >= 18.0 && maxAsthVis <= 25.0 && (maxAsthVis - minAsthVis) > 0.5) &&
            (minCrustDensity < 2850.0 && maxCrustDensity >= 2950.0 && (maxCrustDensity - minCrustDensity) > 120.0) &&
            (maxCrustAge > 500.0 * kSecondsPerYear && minCrustAge < 0.55 * maxCrustAge) &&
            (basaltCells >= 1U && graniteCells >= 1U) &&
            (std::abs(diag100y.relativeMassDrift) < 1.0e-13) &&
            (std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-13) &&
            (std::abs(diag2000y.relativeMassDrift) < 1.0e-13) &&
            (std::abs(diag2000y.relativeEnergyBudgetDrift) < 1.0e-13) &&
            (std::abs(diag100y.relativeCrustMantleMassDrift) < 1.0e-14) &&
            (std::abs(diag2000y.relativeCrustMantleMassDrift) < 1.0e-14);

        if (!slice43Passed) {
            std::fprintf(
                stderr,
                "  [diag #95 CPU] relief100y=%.1f m relief2000y=%.1f m maxChem=%.1f m maxFelsic=%.3f lithCells=%zu/%u "
                "asthLogVis=%.2f..%.2f rho=%.0f..%.0f age=%.1f..%.1f y basalt=%zu granite=%zu drift=%.2e/%.2e\n",
                relief100y, relief2000y, diag2000y.maximumChemicalCrustThicknessMeters,
                diag2000y.maximumCrustFelsicFraction, distinctLithosphereCells, grid.totalCellCount,
                minAsthVis, maxAsthVis, minCrustDensity, maxCrustDensity,
                minCrustAge / kSecondsPerYear, maxCrustAge / kSecondsPerYear,
                basaltCells, graniteCells, diag100y.relativeEnergyBudgetDrift, diag2000y.relativeEnergyBudgetDrift
            );
        }
        failures += checkInteriorCondition(
            slice43Passed,
            "Slice 4.3 (#95): 3-layer separation, Peridotite->Basalt->Granite differentiation, crust age resurfacing & Airy isostatic mountains (+100/+2000y, < 1e-13 closure)"
        );
    }

    // 11. Slice 4.3 (#95): Same-seed A/B physics toggle comparison (Exp A vs Exp A+B vs Exp A+B+Isostasy)
    //     plus non-destructive incremental Airy isostasy over pre-existing baseline bedrock.
    {
        planet::PlanetConfiguration baseConfig{};
        baseConfig.targetCellSpacingKilometers = 650.0;
        baseConfig.lloydRelaxationIterations = 8U;
        baseConfig.randomSeed = 42ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            baseConfig.targetCellSpacingKilometers, baseConfig.planetRadiusMeters, baseConfig.lloydRelaxationIterations
        );

        // Exp A: Cooling & conductive crust only (no plumes, no differentiation/isostasy).
        planet::PlanetConfiguration expAConfig = baseConfig;
        planet::applyPlanetPhysicsToggles(expAConfig, planet::PlanetPhysicsToggles{true, false, false, false});
        planet::PlanetState expAState = planet::initializePlanetState(grid, expAConfig);
        planet::advancePlanetRadiativeJump(grid, expAConfig, expAState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diagA = planet::computePlanetDiagnostics(grid, expAConfig, expAState);

        // Exp A+B: Cooling + Rayleigh-Benard plumes, no differentiation/isostasy.
        planet::PlanetConfiguration expABConfig = baseConfig;
        planet::applyPlanetPhysicsToggles(expABConfig, planet::PlanetPhysicsToggles{true, true, false, false});
        planet::PlanetState expABState = planet::initializePlanetState(grid, expABConfig);
        planet::advancePlanetRadiativeJump(grid, expABConfig, expABState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diagAB = planet::computePlanetDiagnostics(grid, expABConfig, expABState);

        // Exp A+B+Isostasy: Full Slice 4.3 physics enabled.
        planet::PlanetConfiguration expFullConfig = baseConfig;
        planet::applyPlanetPhysicsToggles(expFullConfig, planet::PlanetPhysicsToggles{true, true, true, false});
        planet::PlanetState expFullState = planet::initializePlanetState(grid, expFullConfig);
        // Also verify pre-existing baseline bedrock offset (+250 m) is preserved incrementally.
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            expFullState.bedrockElevationMeters[i] = 250.0;
        }
        planet::advancePlanetRadiativeJump(grid, expFullConfig, expFullState, 100.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diagFull = planet::computePlanetDiagnostics(grid, expFullConfig, expFullState);

        const double reliefA = diagA.maximumBedrockElevationMeters - diagA.minimumBedrockElevationMeters;
        const double reliefAB = diagAB.maximumBedrockElevationMeters - diagAB.minimumBedrockElevationMeters;
        const double reliefFull = diagFull.maximumBedrockElevationMeters - diagFull.minimumBedrockElevationMeters;
        const bool abTogglesPassed =
            (diagA.maximumTemperatureKelvin < 400.0) &&
            (reliefA < 1.0e-9) &&
            (diagA.maximumCrustFelsicFraction < 1.0e-9) &&
            (diagAB.maximumTemperatureKelvin > 1400.0) &&
            (reliefAB < 1.0e-9) &&
            (diagAB.maximumCrustFelsicFraction < 1.0e-9) &&
            (diagFull.maximumTemperatureKelvin > 1400.0) &&
            (reliefFull > 800.0) &&
            (diagFull.maximumBedrockElevationMeters > 1000.0) &&
            (diagFull.maximumChemicalCrustThicknessMeters > 500.0) &&
            (diagFull.maximumCrustFelsicFraction >= 0.24) &&
            (std::abs(diagFull.relativeEnergyBudgetDrift) < 1.0e-13);

        if (!abTogglesPassed) {
            std::fprintf(
                stderr,
                "  [diag #95 A/B CPU] A(maxT=%.1f relief=%.2f) | AB(maxT=%.1f relief=%.2f) | Full(maxT=%.1f relief=%.1f maxBed=%.1f maxChem=%.1f maxFelsic=%.3f drift=%.2e)\n",
                diagA.maximumTemperatureKelvin, reliefA, diagAB.maximumTemperatureKelvin, reliefAB,
                diagFull.maximumTemperatureKelvin, reliefFull, diagFull.maximumBedrockElevationMeters,
                diagFull.maximumChemicalCrustThicknessMeters, diagFull.maximumCrustFelsicFraction,
                diagFull.relativeEnergyBudgetDrift
            );
        }
        failures += checkInteriorCondition(
            abTogglesPassed,
            "Slice 4.3 (#95): Same-seed A/B toggles (Exp A vs Exp A+B vs Exp A+B+Isostasy) & incremental baseline bedrock preservation"
        );
    }

    // 12. Slice 4.3 (#95 review Finding 2 exact repro): Basal anatexis + restite delamination and volcanic extraction
    //     must strictly conserve BOTH total silicate column mass (M_crust + M_mantle_source == const) and felsic mass.
    {
        interior::PlanetInteriorConfiguration cfg{};
        cfg.plumeVolcanicExtractionRateMetersPerSecondAt100K = 0.0; // Pure basal anatexis reworking (exact repro)
        const double h0 = 10000.0;
        const double f0 = 0.25;
        const double rho0 = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f0);
        const double mCrust0 = h0 * rho0;
        const double mMantle0 = interior::computeInitialUpperMantleSourceMassKilogramsPerSquareMeter(cfg);
        const double mFelsic0 = mCrust0 * f0;

        const interior::CrustalIsostasyStepResult reworked = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            12000.0,
            12000.0,
            h0,
            f0,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            2030.0,
            2000.0 * kSecondsPerYear,
            0.0
        );
        const double mCrust1 =
            reworked.updatedChemicalCrustThicknessMeters * reworked.updatedCrustBulkDensityKilogramsPerCubicMeter;
        const double mMantle1 = mMantle0 + reworked.updatedMantleSourceMassDeltaKilogramsPerSquareMeter;
        const double totalMassErr = std::abs((mCrust1 + mMantle1) - (mCrust0 + mMantle0)) / mCrust0;
        const double felsicMassErr = std::abs(mCrust1 * reworked.updatedCrustFelsicFraction - mFelsic0) / mFelsic0;
        const double thickRhoErr =
            std::abs(mCrust1 - reworked.updatedChemicalCrustMassKilogramsPerSquareMeter) / mCrust0;

        // Also verify volcanic extraction from mantle into crust conserves total mass identically.
        interior::PlanetInteriorConfiguration extractCfg{};
        const interior::CrustalIsostasyStepResult extracted = interior::advanceCrustalDifferentiationAndIsostasy(
            extractCfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            100.0,
            200.0,
            500.0,
            0.50,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            2150.0,
            100.0 * kSecondsPerYear,
            0.0
        );
        const double mExt0 = 500.0 * interior::computeCrustBulkDensityKilogramsPerCubicMeter(extractCfg, 0.50);
        const double mExt1 =
            extracted.updatedChemicalCrustThicknessMeters * extracted.updatedCrustBulkDensityKilogramsPerCubicMeter;
        const double extractMassErr =
            std::abs((mExt1 + extracted.updatedMantleSourceMassDeltaKilogramsPerSquareMeter) - mExt0) /
            std::max(mExt1, 1.0);

        const bool massClosed =
            (reworked.updatedCrustFelsicFraction > 0.65) &&
            (reworked.updatedCrustBulkDensityKilogramsPerCubicMeter < rho0) &&
            (reworked.delaminatedRestiteMassKilogramsPerSquareMeter > 1.0e6) &&
            (reworked.updatedChemicalCrustThicknessMeters < h0) &&
            (totalMassErr < 1.0e-14) &&
            (felsicMassErr < 1.0e-14) &&
            (thickRhoErr < 1.0e-14) &&
            (extracted.updatedMantleSourceMassDeltaKilogramsPerSquareMeter < -1.0e6) &&
            (extractMassErr < 1.0e-14);
        if (!massClosed) {
            std::fprintf(
                stderr,
                "  [diag #95 Finding 2] f=%.4f rho=%.2f->%.2f h=%.1f->%.1f delam=%.2e totErr=%.2e felsErr=%.2e extErr=%.2e\n",
                reworked.updatedCrustFelsicFraction, rho0, reworked.updatedCrustBulkDensityKilogramsPerCubicMeter,
                h0, reworked.updatedChemicalCrustThicknessMeters, reworked.delaminatedRestiteMassKilogramsPerSquareMeter,
                totalMassErr, felsicMassErr, extractMassErr
            );
        }
        failures += checkInteriorCondition(
            massClosed,
            "Slice 4.3 (#95 review Finding 2): Basal anatexis restite delamination & mantle extraction conserve crust+mantle & felsic mass (< 1e-14)"
        );
    }

    // 13. Slice 4.3 (#95 follow-up P1 exact repro): 34,900 m crust @ f=0.85 with 70->82 km lid growth must
    //     cap cleanly at <= 35,000 m via exact harmonic volume mixing with ZERO mass loss across consecutive steps
    //     and ZERO destructive input clamping on pre-existing over-cap columns.
    {
        interior::PlanetInteriorConfiguration cfg{};
        const double h0 = 34900.0;
        const double f0 = 0.85;
        const double rho0 = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f0);
        const double mCrust0 = h0 * rho0;
        const double mFelsic0 = mCrust0 * f0;
        const double mMantleDelta0 = -mCrust0;
        const double mFelsicDelta0 = -mFelsic0;

        const interior::CrustalIsostasyStepResult step1 = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            70000.0,
            82000.0,
            h0,
            f0,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            1850.0,
            kSecondsPerYear,
            mMantleDelta0,
            mFelsicDelta0,
            mCrust0
        );
        const interior::CrustalIsostasyStepResult step2 = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            82000.0,
            85000.0,
            step1.updatedChemicalCrustThicknessMeters,
            step1.updatedCrustFelsicFraction,
            step1.updatedCrustAgeSeconds,
            step1.updatedIsostaticElevationMeters,
            step1.updatedBedrockElevationMeters,
            400.0,
            1.0,
            1850.0,
            kSecondsPerYear,
            step1.updatedMantleSourceMassDeltaKilogramsPerSquareMeter,
            step1.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter,
            step1.updatedChemicalCrustMassKilogramsPerSquareMeter
        );

        const double step1TotDrift =
            std::abs(step1.updatedChemicalCrustMassKilogramsPerSquareMeter +
                     step1.updatedMantleSourceMassDeltaKilogramsPerSquareMeter) / mCrust0;
        const double step2TotDrift =
            std::abs(step2.updatedChemicalCrustMassKilogramsPerSquareMeter +
                     step2.updatedMantleSourceMassDeltaKilogramsPerSquareMeter) / mCrust0;
        const double step2FelsicDrift =
            std::abs(step2.updatedChemicalCrustMassKilogramsPerSquareMeter * step2.updatedCrustFelsicFraction +
                     step2.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter) / mFelsic0;

        // Also test a synthetic pre-existing over-cap column (37,361.49 m @ f=0.85) across a step:
        // must NEVER destructively clamp stored mass (zero mass loss, zero further extraction).
        const double overH = 37361.49;
        const double overM = overH * rho0;
        const interior::CrustalIsostasyStepResult overStep = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            82000.0,
            83000.0,
            overH,
            f0,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            1850.0,
            86400.0,
            -overM,
            -(overM * f0),
            overM
        );
        const double overTotDrift =
            std::abs(overStep.updatedChemicalCrustMassKilogramsPerSquareMeter +
                     overStep.updatedMantleSourceMassDeltaKilogramsPerSquareMeter) / overM;

        const bool capConserved =
            (step1.updatedChemicalCrustThicknessMeters <= cfg.maximumChemicalCrustThicknessMeters + 1.0e-6) &&
            (step2.updatedChemicalCrustThicknessMeters <= cfg.maximumChemicalCrustThicknessMeters + 1.0e-6) &&
            (step1.updatedChemicalCrustThicknessMeters >= cfg.maximumChemicalCrustThicknessMeters - 1.0e-3) &&
            (step1TotDrift < 1.0e-14) &&
            (step2TotDrift < 1.0e-14) &&
            (step2FelsicDrift < 1.0e-14) &&
            (std::abs(overStep.updatedChemicalCrustThicknessMeters - overH) < 1.0e-6) &&
            (overTotDrift < 1.0e-14);
        if (!capConserved) {
            std::fprintf(
                stderr,
                "  [diag #95 P1] h1=%.4f h2=%.4f drift1=%.2e drift2=%.2e felsDrift2=%.2e overH=%.4f overDrift=%.2e\n",
                step1.updatedChemicalCrustThicknessMeters, step2.updatedChemicalCrustThicknessMeters,
                step1TotDrift, step2TotDrift, step2FelsicDrift,
                overStep.updatedChemicalCrustThicknessMeters, overTotDrift
            );
        }
        failures += checkInteriorCondition(
            capConserved,
            "Slice 4.3 (#95 follow-up P1): Exact volume-conserving 35 km cap & zero destructive input clamping (< 1e-14)"
        );
    }

    // 14. Slice 4.3 (#95 follow-up P2 exact repro): Remelting 6 km crust @ f=0.75 returns felsic mass to the
    //     mantle reservoir; repeated remelt -> re-extract cycles conserve BOTH total silicate mass and felsic
    //     component mass (< 1e-14), and recycled felsic mantle produces measurably more felsic melt than depleted mantle.
    {
        interior::PlanetInteriorConfiguration cfg{};
        const double h0 = 6000.0;
        const double f0 = 0.75;
        const double rho0 = interior::computeCrustBulkDensityKilogramsPerCubicMeter(cfg, f0);
        double curH = h0;
        double curF = f0;
        double curM = h0 * rho0;
        double curAge = 0.0;
        double curIso = 0.0;
        double curBed = 0.0;
        double curMantleDelta = -curM;
        double curMantleFelsicDelta = -(curM * curF);
        const double initTotalBalance = curM + curMantleDelta;
        const double initFelsicBalance = curM * curF + curMantleFelsicDelta;

        double firstRemeltReturnedFelsic = 0.0;
        double maxTotalErr = 0.0;
        double maxFelsicErr = 0.0;
        for (int cycle = 0; cycle < 3; ++cycle) {
            const double prevMantleFelsic = curMantleFelsicDelta;
            const auto remelted = interior::advanceCrustalDifferentiationAndIsostasy(
                cfg,
                material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
                0.0,
                0.0,
                curH,
                curF,
                curAge,
                curIso,
                curBed,
                2050.0,
                0.0,
                1850.0,
                50.0 * kSecondsPerYear,
                curMantleDelta,
                curMantleFelsicDelta,
                curM
            );
            if (cycle == 0) {
                firstRemeltReturnedFelsic =
                    remelted.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter - prevMantleFelsic;
            }
            curH = remelted.updatedChemicalCrustThicknessMeters;
            curF = remelted.updatedCrustFelsicFraction;
            curM = remelted.updatedChemicalCrustMassKilogramsPerSquareMeter;
            curAge = remelted.updatedCrustAgeSeconds;
            curIso = remelted.updatedIsostaticElevationMeters;
            curBed = remelted.updatedBedrockElevationMeters;
            curMantleDelta = remelted.updatedMantleSourceMassDeltaKilogramsPerSquareMeter;
            curMantleFelsicDelta = remelted.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter;
            maxTotalErr = std::max(maxTotalErr, std::abs((curM + curMantleDelta) - initTotalBalance) / (h0 * rho0));
            maxFelsicErr = std::max(maxFelsicErr, std::abs((curM * curF + curMantleFelsicDelta) - initFelsicBalance) / (h0 * rho0 * f0));

            const auto reextracted = interior::advanceCrustalDifferentiationAndIsostasy(
                cfg,
                material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
                1000.0,
                9000.0,
                curH,
                curF,
                curAge,
                curIso,
                curBed,
                400.0,
                1.0,
                2050.0,
                100.0 * kSecondsPerYear,
                curMantleDelta,
                curMantleFelsicDelta,
                curM
            );
            curH = reextracted.updatedChemicalCrustThicknessMeters;
            curF = reextracted.updatedCrustFelsicFraction;
            curM = reextracted.updatedChemicalCrustMassKilogramsPerSquareMeter;
            curAge = reextracted.updatedCrustAgeSeconds;
            curIso = reextracted.updatedIsostaticElevationMeters;
            curBed = reextracted.updatedBedrockElevationMeters;
            curMantleDelta = reextracted.updatedMantleSourceMassDeltaKilogramsPerSquareMeter;
            curMantleFelsicDelta = reextracted.updatedMantleFelsicMassDeltaKilogramsPerSquareMeter;
            maxTotalErr = std::max(maxTotalErr, std::abs((curM + curMantleDelta) - initTotalBalance) / (h0 * rho0));
            maxFelsicErr = std::max(maxFelsicErr, std::abs((curM * curF + curMantleFelsicDelta) - initFelsicBalance) / (h0 * rho0 * f0));
        }

        // Verify Shaw (1970) sensitivity: felsic-enriched mantle (returned felsic crust) yields f_ext > 0.50,
        // while depleted mantle yields f_ext < 0.50 (never hardcoded fixed f=0.50).
        const auto enrichedExtract = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            0.0,
            4000.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            1850.0,
            kSecondsPerYear,
            +2.0e7,
            +1.5e7,
            0.0
        );
        const auto depletedExtract = interior::advanceCrustalDifferentiationAndIsostasy(
            cfg,
            material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite),
            0.0,
            4000.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            400.0,
            1.0,
            1850.0,
            kSecondsPerYear,
            -2.0e7,
            -1.5e7,
            0.0
        );

        const bool felsicCycleClosed =
            (firstRemeltReturnedFelsic > 3.5e6 && firstRemeltReturnedFelsic < 4.5e6) &&
            (maxTotalErr < 1.0e-14) &&
            (maxFelsicErr < 1.0e-14) &&
            (enrichedExtract.updatedCrustFelsicFraction > 0.52) &&
            (depletedExtract.updatedCrustFelsicFraction < 0.48);
        if (!felsicCycleClosed) {
            std::fprintf(
                stderr,
                "  [diag #95 P2] retFels=%.2e maxTotErr=%.2e maxFelsErr=%.2e fEnr=%.4f fDep=%.4f\n",
                firstRemeltReturnedFelsic, maxTotalErr, maxFelsicErr,
                enrichedExtract.updatedCrustFelsicFraction, depletedExtract.updatedCrustFelsicFraction
            );
        }
        failures += checkInteriorCondition(
            felsicCycleClosed,
            "Slice 4.3 (#95 follow-up P2): Mantle felsic reservoir closes repeated remelt/extraction cycles (< 1e-14) & responds to enrichment"
        );
    }

    return failures;
}

} // namespace derivean::simulation::test
