#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereRestHoldAndSensibleHeat(const render::device::GraphicsDevice& graphicsDevice) {
    // 1. Isothermal Second-Law equilibrium (T_s = T_1 = T_2 = T_space = 300 K, solar off): zero drift across live + jump.
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3837ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = true;
        options.enableSolarInsolation = false;
        options.initialMeanTemperatureKelvin = 300.0;
        options.spaceBackgroundTemperatureKelvin = 300.0;
        options.referenceFluidDepthMeters = 1.0;
        options.atmosphereConfiguration.longwaveOpticalDepth = 2.4;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 300.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 300.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const bool held =
            advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 60, 1.0 / 60.0) &&
            advanceRadiativeTimeJumpsAndSync(graphicsDevice, simulationEngine, worldState, 1, 10.0 * julianYearSeconds);
        simulationEngine.shutdown();
        if (!held) {
            return false;
        }
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        const double maximumDriftKelvin = std::max({
            std::abs(diagnostics.meanTemperatureKelvin - 300.0),
            std::abs(diagnostics.meanLowerAtmosphereTemperatureKelvin - 300.0),
            std::abs(diagnostics.meanUpperAtmosphereTemperatureKelvin - 300.0),
        });
        if (maximumDriftKelvin > 1.0e-3 || std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (isothermal equilibrium hold): maximumDrift=%.3e K budgetDrift=%.3e\n",
                maximumDriftKelvin,
                diagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 2. Solar-forced coupled radiative-sensible-convective rest stability across +10y radiative jump.
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3838ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = true;
        options.enableSolarInsolation = true;
        options.initialMeanTemperatureKelvin = 300.0;
        options.referenceFluidDepthMeters = 20.0;
        options.atmosphereConfiguration.longwaveOpticalDepth = 2.0;
        options.atmosphereConfiguration.shortwaveOpticalDepth = 0.08;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0012;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 260.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 220.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const bool settled = advanceOrbitalWarpYearsAndSync(graphicsDevice, simulationEngine, worldState, 25.0, 512U);
        const double settledSurfaceKelvin = worldState.latestPlanetDiagnostics.meanTemperatureKelvin;
        const double settledLowerKelvin = worldState.latestPlanetDiagnostics.meanLowerAtmosphereTemperatureKelvin;
        const double settledUpperKelvin = worldState.latestPlanetDiagnostics.meanUpperAtmosphereTemperatureKelvin;
        const bool held = settled &&
            advanceOrbitalWarpYearsAndSync(graphicsDevice, simulationEngine, worldState, 10.0, 512U);
        simulationEngine.shutdown();
        if (!held) {
            return false;
        }
        const auto& afterHold = worldState.latestPlanetDiagnostics;
        const double maximumHoldDriftKelvin = std::max({
            std::abs(afterHold.meanTemperatureKelvin - settledSurfaceKelvin),
            std::abs(afterHold.meanLowerAtmosphereTemperatureKelvin - settledLowerKelvin),
            std::abs(afterHold.meanUpperAtmosphereTemperatureKelvin - settledUpperKelvin),
        });
        const bool verticalOrderValid =
            afterHold.meanTemperatureKelvin > afterHold.meanLowerAtmosphereTemperatureKelvin &&
            afterHold.meanLowerAtmosphereTemperatureKelvin > afterHold.meanUpperAtmosphereTemperatureKelvin;
        if (maximumHoldDriftKelvin > 0.05 ||
            !verticalOrderValid ||
            std::abs(afterHold.relativeEnergyBudgetDrift) > 1.0e-9) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (radiative rest hold +10y): maximumDrift=%.4f K "
                "surface=%.2f lower=%.2f upper=%.2f budgetDrift=%.3e\n",
                maximumHoldDriftKelvin,
                afterHold.meanTemperatureKelvin,
                afterHold.meanLowerAtmosphereTemperatureKelvin,
                afterHold.meanUpperAtmosphereTemperatureKelvin,
                afterHold.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 3. Isolated bulk aerodynamic sensible heat relaxation (Garratt 1992): radiation, solar, convection off.
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3839ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = false;
        options.enableSolarInsolation = false;
        // Small-perturbation regime (305 K vs 300 K) keeps ideal-gas density rho_air = p / (R_d * T_1)
        // within 0.25% over 0.5 * tau_H so the GPU tracks the constant-conductance analytic exponential tightly.
        options.initialMeanTemperatureKelvin = 305.0;
        options.referenceFluidDepthMeters = 1.0;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0012;
        options.atmosphereConfiguration.minimumSurfaceWindSpeedMetersPerSecond = 1.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = false;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 300.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 250.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(
            worldState.planetConfiguration.primaryFluidMaterial
        );
        const auto thermodynamicProperties = simulation::material::getMaterialProperties(thermodynamicMaterial);
        const double solidHeatCapacityRatio =
            simulation::material::computeSolidSpecificHeatCapacityRatio(thermodynamicMaterial);
        const double surfaceCapacity =
            thermodynamicProperties.referenceDensityKilogramsPerCubicMeter *
            thermodynamicProperties.specificHeatCapacityJoulesPerKilogramKelvin *
            solidHeatCapacityRatio *
            options.referenceFluidDepthMeters;
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[0U];
        const double lowerCapacity =
            lowerMass * options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
        const double conductance = simulation::planet::computeBulkSensibleHeatConductanceWattsPerSquareMeterKelvin(
            options.atmosphereConfiguration,
            lowerMass,
            upperMass,
            worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared,
            300.0,
            0.0
        );
        const double relaxationTimescaleSeconds =
            (surfaceCapacity * lowerCapacity) / (conductance * (surfaceCapacity + lowerCapacity));
        const double testJumpSeconds = 0.5 * relaxationTimescaleSeconds;
        const double expectedTemperatureDifference = 5.0 * std::exp(-0.5);

        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const bool stepped = advanceRadiativeTimeJumpsAndSync(
            graphicsDevice, simulationEngine, worldState, 1, testJumpSeconds
        );
        simulationEngine.shutdown();
        if (!stepped) {
            return false;
        }
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        const double measuredTemperatureDifference =
            diagnostics.meanTemperatureKelvin - diagnostics.meanLowerAtmosphereTemperatureKelvin;
        const double relativeError =
            std::abs(measuredTemperatureDifference - expectedTemperatureDifference) / expectedTemperatureDifference;
        const double upperDriftKelvin = std::abs(diagnostics.meanUpperAtmosphereTemperatureKelvin - 250.0);
        if (relativeError > 5.0e-3 ||
            upperDriftKelvin > 1.0e-4 ||
            std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-10) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (Garratt sensible heat): measuredDelta=%.4f K expectedDelta=%.4f K "
                "relativeError=%.3e upperDrift=%.3e drift=%.3e\n",
                measuredTemperatureDifference,
                expectedTemperatureDifference,
                relativeError,
                upperDriftKelvin,
                diagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
        std::printf(
            "[test-atmosphere] rest hold & Garratt sensible heat: delta=%.3f/%.3f K (error=%.2e) budgetDrift=%+.2e\n",
            measuredTemperatureDifference,
            expectedTemperatureDifference,
            relativeError,
            diagnostics.relativeEnergyBudgetDrift
        );
    }

    return true;
}

} // namespace derivean::application::test::atmosphere
