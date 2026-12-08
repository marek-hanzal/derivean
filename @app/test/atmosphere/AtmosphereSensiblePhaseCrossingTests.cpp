#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

namespace {

struct SensibleExchangeSummary {
    double meanSurfaceKelvin = 0.0;
    double meanLowerKelvin = 0.0;
    double meanUpperKelvin = 0.0;
    double relativeEnergyBudgetDrift = 0.0;
    double surfaceAtmosphereResidual = 0.0;
    std::uint64_t completedSteps = 0ULL;
};

bool runIsolatedSensibleJump(
    const render::device::GraphicsDevice& graphicsDevice,
    const AtmosphereWorldOptions& options,
    int jumpCount,
    double totalDurationYears,
    SensibleExchangeSummary& summaryOut
) {
    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const double perJumpSeconds = (totalDurationYears / static_cast<double>(jumpCount)) * julianYearSeconds;
    const bool evolved = advanceRadiativeTimeJumpsAndSync(
        graphicsDevice, simulationEngine, worldState, jumpCount, perJumpSeconds
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    summaryOut = SensibleExchangeSummary{
        diagnostics.meanTemperatureKelvin,
        diagnostics.meanLowerAtmosphereTemperatureKelvin,
        diagnostics.meanUpperAtmosphereTemperatureKelvin,
        std::abs(diagnostics.relativeEnergyBudgetDrift),
        std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState)),
        worldState.completedSimulationSteps,
    };
    return true;
}

bool verifySensiblePhasePair(
    const render::device::GraphicsDevice& graphicsDevice,
    const char* caseLabel,
    const AtmosphereWorldOptions& options,
    bool surfaceStartsWarmer,
    double expectedUpperKelvin,
    SensibleExchangeSummary& singleJumpOut
) {
    SensibleExchangeSummary singleJump{};
    SensibleExchangeSummary splitJump{};
    if (!runIsolatedSensibleJump(graphicsDevice, options, 1, 1000.0, singleJump) ||
        !runIsolatedSensibleJump(graphicsDevice, options, 128, 1000.0, splitJump)) {
        return false;
    }
    singleJumpOut = singleJump;

    const double overshootKelvin = surfaceStartsWarmer
        ? (singleJump.meanLowerKelvin - singleJump.meanSurfaceKelvin)
        : (singleJump.meanSurfaceKelvin - singleJump.meanLowerKelvin);
    const double equilibriumGapKelvin = std::abs(singleJump.meanSurfaceKelvin - singleJump.meanLowerKelvin);
    const double splitDifferenceKelvin = std::max(
        std::abs(singleJump.meanSurfaceKelvin - splitJump.meanSurfaceKelvin),
        std::abs(singleJump.meanLowerKelvin - splitJump.meanLowerKelvin)
    );
    const double upperDriftKelvin = std::max(
        std::abs(singleJump.meanUpperKelvin - expectedUpperKelvin),
        std::abs(splitJump.meanUpperKelvin - expectedUpperKelvin)
    );

    const bool passed =
        singleJump.completedSteps == 1ULL &&
        overshootKelvin < 1.0e-3 &&
        equilibriumGapKelvin < 1.0e-2 &&
        splitDifferenceKelvin < 1.0e-2 &&
        upperDriftKelvin < 1.0e-4 &&
        singleJump.relativeEnergyBudgetDrift < 1.0e-10 &&
        splitJump.relativeEnergyBudgetDrift < 1.0e-10 &&
        singleJump.surfaceAtmosphereResidual < 1.0e-9;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (%s): steps=%llu single=%.4f/%.4f/%.4f K split=%.4f/%.4f K "
            "overshoot=%.4e K splitDiff=%.4e K upperDrift=%.4e K drift=%.3e\n",
            caseLabel,
            static_cast<unsigned long long>(singleJump.completedSteps),
            singleJump.meanSurfaceKelvin,
            singleJump.meanLowerKelvin,
            singleJump.meanUpperKelvin,
            splitJump.meanSurfaceKelvin,
            splitJump.meanLowerKelvin,
            overshootKelvin,
            splitDifferenceKelvin,
            upperDriftKelvin,
            singleJump.relativeEnergyBudgetDrift
        );
        return false;
    }
    return true;
}

AtmosphereWorldOptions makeIsolatedSensibleOptions(
    std::uint64_t seed,
    simulation::material::MaterialIdentifier primaryFluidMaterial,
    double fluidDepthMeters,
    double initialSurfaceKelvin,
    double initialLowerKelvin,
    double initialUpperKelvin
) {
    AtmosphereWorldOptions options{};
    options.randomSeed = seed;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialEpochYears = 10000.0;
    options.primaryFluidMaterial = primaryFluidMaterial;
    options.referenceFluidDepthMeters = fluidDepthMeters;
    options.initialMeanTemperatureKelvin = initialSurfaceKelvin;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = initialLowerKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = initialUpperKelvin;
    return options;
}

} // namespace

bool verifyAtmosphereSensiblePhaseCrossing(const render::device::GraphicsDevice& graphicsDevice) {
    const auto moltenPeridotite =
        simulation::material::makeMoltenMaterial(simulation::material::MaterialIdentifier::Peridotite);

    // 1. Cooling across solidus/liquidus (exact P2 #2 case: 1600 K mush surface / 300 K air -> ~867.074 K solid).
    SensibleExchangeSummary coolingMushSummary{};
    const auto coolingMushOptions = makeIsolatedSensibleOptions(383ULL, moltenPeridotite, 1.0, 1600.0, 300.0, 250.0);
    if (!verifySensiblePhasePair(graphicsDevice, "sensible cooling mush->solid", coolingMushOptions, true, 250.0, coolingMushSummary)) {
        return false;
    }

    // 2. Warming across solidus/liquidus (1000 K solid surface / 2600 K air -> crosses 1400 K solidus into mush).
    SensibleExchangeSummary warmingSolidSummary{};
    const auto warmingSolidOptions = makeIsolatedSensibleOptions(38311ULL, moltenPeridotite, 1.0, 1000.0, 2600.0, 250.0);
    if (!verifySensiblePhasePair(graphicsDevice, "sensible warming solid->mush", warmingSolidOptions, false, 250.0, warmingSolidSummary)) {
        return false;
    }
    if (warmingSolidSummary.meanSurfaceKelvin <= 1400.0) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (sensible warming solid->mush): did not cross 1400 K solidus (%.3f K)\n",
            warmingSolidSummary.meanSurfaceKelvin
        );
        return false;
    }

    // 3. Full 3-segment isothermal Water/Ice crossing (320 K liquid -> 273.15 K plateau -> solid ice < 270 K).
    SensibleExchangeSummary isothermalSummary{};
    const auto isothermalOptions = makeIsolatedSensibleOptions(
        38312ULL, simulation::material::MaterialIdentifier::Water, 1.0, 320.0, 100.0, 170.0
    );
    if (!verifySensiblePhasePair(graphicsDevice, "sensible cooling water->ice", isothermalOptions, true, 170.0, isothermalSummary)) {
        return false;
    }
    if (isothermalSummary.meanSurfaceKelvin >= 270.0) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (sensible cooling water->ice): did not freeze past 273.15 K plateau (%.3f K)\n",
            isothermalSummary.meanSurfaceKelvin
        );
        return false;
    }

    // 4. Single-phase control (600 K solid surface / 300 K air -> stays strictly below 1400 K solidus).
    SensibleExchangeSummary singlePhaseSummary{};
    const auto singlePhaseOptions = makeIsolatedSensibleOptions(38313ULL, moltenPeridotite, 1.0, 600.0, 300.0, 250.0);
    if (!verifySensiblePhasePair(graphicsDevice, "sensible single-phase control", singlePhaseOptions, true, 250.0, singlePhaseSummary)) {
        return false;
    }

    const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(moltenPeridotite);
    const auto thermodynamicProperties = simulation::material::getMaterialProperties(thermodynamicMaterial);
    const double solidHeatCapacityRatio =
        simulation::material::computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
    const double surfaceCapacity =
        thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
        thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin *
        solidHeatCapacityRatio *
        singlePhaseOptions.referenceFluidDepthMeters;
    const engine::world::SimulationWorldState referenceWorld = createAtmosphereContractWorld(singlePhaseOptions);
    const double lowerCapacity =
        referenceWorld.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U] *
        singlePhaseOptions.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    const double expectedSinglePhaseEquilibrium =
        (surfaceCapacity * 600.0 + lowerCapacity * 300.0) / (surfaceCapacity + lowerCapacity);
    const double singlePhaseAnalyticError =
        std::abs(singlePhaseSummary.meanSurfaceKelvin - expectedSinglePhaseEquilibrium);
    if (singlePhaseAnalyticError > 1.0e-2) {
        std::fprintf(
            stderr,
            "[test-atmosphere] FAILED (single-phase analytic equilibrium): measured=%.4f K expected=%.4f K error=%.4e K\n",
            singlePhaseSummary.meanSurfaceKelvin,
            expectedSinglePhaseEquilibrium,
            singlePhaseAnalyticError
        );
        return false;
    }

    std::printf(
        "[test-atmosphere] sensible phase-crossing (+1000y): cool=%.3f K warm=%.3f K water->ice=%.3f K "
        "singlePhase=%.3f/%.3f K\n",
        coolingMushSummary.meanSurfaceKelvin,
        warmingSolidSummary.meanSurfaceKelvin,
        isothermalSummary.meanSurfaceKelvin,
        singlePhaseSummary.meanSurfaceKelvin,
        expectedSinglePhaseEquilibrium
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
