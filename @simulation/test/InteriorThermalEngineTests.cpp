// Cohesive CPU FP64 unit tests for Slice 4.1 (#93) radiogenic/crust engine & Slice 4.2 (#94) multi-kyr plumes, return flow, diffusion, remelting, and d_eq=0 continuity (514 lines).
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

    // 4. Slice 4.2 (#94): Deterministic seeded mantle plumes, zero-mean initial mantle energy,
    //    and persistent volcanic hotspots with local crustal thinning across +10y -> +100y.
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
        const bool sameSeedIdentical = (stateA1.mantleTemperatureDeltaKelvin == stateA2.mantleTemperatureDeltaKelvin);
        const bool diffSeedDistinct = (stateA1.mantleTemperatureDeltaKelvin != stateB.mantleTemperatureDeltaKelvin);
        const double zeroMeanError =
            std::abs(diag0.meanMantleTemperatureKelvin - configA.interiorConfiguration.initialMantlePotentialTemperatureKelvin);

        planet::advancePlanetRadiativeJump(grid, configA, stateA1, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag10y = planet::computePlanetDiagnostics(grid, configA, stateA1);
        planet::advancePlanetRadiativeJump(grid, configA, stateA1, 90.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag100y = planet::computePlanetDiagnostics(grid, configA, stateA1);
        const double residual100yVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(stateA1, diag100y)) / stateA1.initialTotalThermalEnergyJoules;

        failures += checkInteriorCondition(
            sameSeedIdentical && diffSeedDistinct &&
                zeroMeanError < 1.0e-12 &&
                diag0.maximumMantleTemperatureKelvin > 2500.0 &&
                diag0.minimumMantleTemperatureKelvin < 2150.0 &&
                diag10y.maximumTemperatureKelvin > 900.0 &&
                diag10y.minimumTemperatureKelvin < 550.0 &&
                diag100y.maximumTemperatureKelvin > 800.0 &&
                diag100y.minimumTemperatureKelvin < 350.0 &&
                diag100y.minimumCrustThicknessMeters < 5.0 &&
                diag100y.maximumCrustThicknessMeters > 70.0 &&
                std::abs(diag100y.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residual100yVsSurface < 1.0e-11,
            "Slice 4.2 (#94): Seeded mantle plumes sustain hot thin-crust volcanic provinces over +100y with < 1e-13 energy closure"
        );
    }

    // 5. Slice 4.2 (#94): Conservative SCVT lateral mantle diffusion narrows thermal contrast with zero energy drift.
    {
        planet::PlanetConfiguration diffConfig{};
        diffConfig.targetCellSpacingKilometers = 440.0;
        diffConfig.lloydRelaxationIterations = 8U;
        diffConfig.randomSeed = 94ULL;
        diffConfig.enableRadiativeCoolingToSpace = false;
        diffConfig.interiorConfiguration.enableRadiogenicDecay = false;
        diffConfig.interiorConfiguration.crustThermalConductivityWattsPerMeterKelvin = 0.0;
        diffConfig.interiorConfiguration.plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 0.0;
        diffConfig.interiorConfiguration.mantleLateralConvectiveDiffusivitySquareMetersPerSecond = 250.0;
        diffConfig.interiorConfiguration.mantleConvectiveReturnDiffusivitySquareMetersPerSecond = 0.0;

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
            "Slice 4.2 (#94): Conservative SCVT lateral mantle diffusion satisfies maximum principle & < 1e-14 conservation"
        );
    }

    // 6. Slice 4.2 (#94): Super-plume actively remelts solidified Peridotite crust (> 1400 K) and thins crust locally.
    {
        planet::PlanetConfiguration remeltConfig{};
        remeltConfig.targetCellSpacingKilometers = 440.0;
        remeltConfig.lloydRelaxationIterations = 8U;
        remeltConfig.randomSeed = 94ULL;
        remeltConfig.initialWaveAmplitudeMeters = 0.0;
        remeltConfig.initialTemperatureAnomalyKelvin = 0.0;
        remeltConfig.initialMeanTemperatureKelvin = 1100.0;
        remeltConfig.interiorConfiguration.initialCrustThicknessMeters = 20.0;
        remeltConfig.interiorConfiguration.plumeExcessTemperatureKelvin = 680.0;

        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            remeltConfig.targetCellSpacingKilometers, remeltConfig.planetRadiusMeters, remeltConfig.lloydRelaxationIterations
        );
        planet::PlanetState remeltState = planet::initializePlanetState(grid, remeltConfig);
        planet::advancePlanetRadiativeJump(grid, remeltConfig, remeltState, 10.0 * kSecondsPerYear);
        const planet::PlanetDiagnostics diag = planet::computePlanetDiagnostics(grid, remeltConfig, remeltState);

        bool foundRemeltedPlumeCell = false;
        bool foundFrozenColdCell = false;
        for (std::uint32_t i = 0U; i < grid.totalCellCount; ++i) {
            if (remeltState.temperatureKelvin[i] > 1600.0 &&
                remeltState.solidFraction[i] < 0.60 &&
                remeltState.crustThicknessMeters[i] < 5.0) {
                foundRemeltedPlumeCell = true;
            }
            if (remeltState.temperatureKelvin[i] < 600.0 &&
                remeltState.solidFraction[i] >= 0.999 &&
                remeltState.crustThicknessMeters[i] > 30.0) {
                foundFrozenColdCell = true;
            }
        }
        const double residualVsSurface =
            std::abs(computeCoupledEnergyResidualJoules(remeltState, diag)) / remeltState.initialTotalThermalEnergyJoules;

        failures += checkInteriorCondition(
            foundRemeltedPlumeCell && foundFrozenColdCell &&
                std::abs(diag.relativeEnergyBudgetDrift) < 1.0e-13 &&
                residualVsSurface < 1.0e-11,
            "Slice 4.2 (#94): Super-plume remelts solidified Peridotite crust (> 1400 K, thinned < 15 m) while cold regions thicken"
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

    // 8. Regression (#94 review P1 #1): Production seed 42 sustains partially molten, glowing (> 1400 K),
    //    thin-crust (< 5 m) hotspots at the same plume cores across +10y -> +100y -> +500y -> +2,000y
    //    while distant cold regions thicken (> 300 m) with exact energy closure (< 1e-13).
    {
        planet::PlanetConfiguration prodConfig{};
        prodConfig.targetCellSpacingKilometers = 440.0;
        prodConfig.lloydRelaxationIterations = 8U;
        prodConfig.randomSeed = 42ULL;
        const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
            prodConfig.targetCellSpacingKilometers, prodConfig.planetRadiusMeters, prodConfig.lloydRelaxationIterations
        );
        planet::PlanetState state = planet::initializePlanetState(grid, prodConfig);

        // Locate the hottest initial plume core and coldest initial background cell.
        std::uint32_t peakPlumeCell = 0U;
        std::uint32_t coldCell = 0U;
        for (std::uint32_t i = 1U; i < grid.totalCellCount; ++i) {
            if (state.mantleTemperatureDeltaKelvin[i] > state.mantleTemperatureDeltaKelvin[peakPlumeCell]) {
                peakPlumeCell = i;
            }
            if (state.mantleTemperatureDeltaKelvin[i] < state.mantleTemperatureDeltaKelvin[coldCell]) {
                coldCell = i;
            }
        }

        const double targetYears[4] = {10.0, 100.0, 500.0, 2000.0};
        double elapsedYears = 0.0;
        bool allHorizonsPersistent = true;
        double finalDrift = 0.0;
        for (double targetYear : targetYears) {
            planet::advancePlanetRadiativeJump(grid, prodConfig, state, (targetYear - elapsedYears) * kSecondsPerYear);
            elapsedYears = targetYear;
            const planet::PlanetDiagnostics diag = planet::computePlanetDiagnostics(grid, prodConfig, state);
            finalDrift = std::abs(diag.relativeEnergyBudgetDrift);
            const bool hotspotAlive =
                state.temperatureKelvin[peakPlumeCell] > 1400.0 &&
                state.solidFraction[peakPlumeCell] < 0.999 &&
                state.crustThicknessMeters[peakPlumeCell] < 5.0;
            const bool coldRegionSolid =
                state.temperatureKelvin[coldCell] < 600.0 &&
                state.solidFraction[coldCell] >= 0.999 &&
                state.crustThicknessMeters[coldCell] > 20.0;
            if (!hotspotAlive || !coldRegionSolid || finalDrift >= 1.0e-13) {
                std::fprintf(
                    stderr,
                    "  [diag #94 multi-kyr CPU y=%.0f] plume(T=%.1f sf=%.3f crust=%.2f Tm=%.1f) cold(T=%.1f sf=%.3f crust=%.1f) drift=%.2e\n",
                    targetYear,
                    state.temperatureKelvin[peakPlumeCell], state.solidFraction[peakPlumeCell],
                    state.crustThicknessMeters[peakPlumeCell],
                    prodConfig.interiorConfiguration.initialMantlePotentialTemperatureKelvin + state.mantleTemperatureDeltaKelvin[peakPlumeCell],
                    state.temperatureKelvin[coldCell], state.solidFraction[coldCell], state.crustThicknessMeters[coldCell],
                    finalDrift
                );
                allHorizonsPersistent = false;
            }
        }
        const bool coldThickenedAt2ky = state.crustThicknessMeters[coldCell] > 300.0;
        failures += checkInteriorCondition(
            allHorizonsPersistent && coldThickenedAt2ky,
            "Slice 4.2 (#94 review P1 #1): Production seed 42 sustains partially molten thin-crust hotspots across +10/+100/+500/+2000y with < 1e-13 closure"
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

    return failures;
}

} // namespace derivean::simulation::test
