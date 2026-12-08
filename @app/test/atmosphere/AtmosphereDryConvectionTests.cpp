#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereDryConvectiveAdjustment(const render::device::GraphicsDevice& graphicsDevice) {
    // 1. Isolated superadiabatic column (450 K lower, 220 K upper) relaxes conservatively to neutral dry adiabat.
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3840ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = false;
        options.enableSolarInsolation = false;
        options.initialMeanTemperatureKelvin = 300.0;
        options.referenceFluidDepthMeters = 1.0;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
        options.atmosphereConfiguration.convectiveAdjustmentTimescaleSeconds = 1800.0;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 450.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 220.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        const double initialAtmosphereEnergy =
            worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules +
            worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules;
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[0U];
        const double poissonExponent =
            simulation::planet::computeAtmospherePoissonExponent(options.atmosphereConfiguration);
        const auto neutralTarget = simulation::planet::computeDryConvectiveNeutralState(
            lowerMass,
            upperMass,
            450.0,
            220.0,
            options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin,
            poissonExponent
        );

        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        // 10 relaxation timescales (18,000 s) -> e^-10 ~ 4.5e-5 residual to neutral dry adiabat.
        const bool adjusted = advanceRadiativeTimeJumpsAndSync(
            graphicsDevice, simulationEngine, worldState, 1, 18000.0
        );
        simulationEngine.shutdown();
        if (!adjusted || !neutralTarget.isConvectivelyUnstable) {
            return false;
        }

        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        const double finalAtmosphereEnergy =
            diagnostics.totalLowerAtmosphereThermalEnergyJoules +
            diagnostics.totalUpperAtmosphereThermalEnergyJoules;
        const double relativeTotalEnergyError =
            std::abs(finalAtmosphereEnergy - initialAtmosphereEnergy) / initialAtmosphereEnergy;
        const double lowerDeltaJoules =
            diagnostics.totalLowerAtmosphereThermalEnergyJoules -
            worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules;
        const double upperDeltaJoules =
            diagnostics.totalUpperAtmosphereThermalEnergyJoules -
            worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules;
        const double lowerTemperatureError = std::abs(
            diagnostics.meanLowerAtmosphereTemperatureKelvin - neutralTarget.neutralLowerLayerTemperatureKelvin
        );
        const double upperTemperatureError = std::abs(
            diagnostics.meanUpperAtmosphereTemperatureKelvin - neutralTarget.neutralUpperLayerTemperatureKelvin
        );

        if (lowerDeltaJoules >= 0.0 ||
            upperDeltaJoules <= 0.0 ||
            relativeTotalEnergyError > 1.0e-6 ||
            std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-9 ||
            lowerTemperatureError > 0.05 ||
            upperTemperatureError > 0.05) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (dry convection neutral): lower=%.3f/%.3f upper=%.3f/%.3f "
                "relativeEnergyError=%.3e budgetDrift=%.3e\n",
                diagnostics.meanLowerAtmosphereTemperatureKelvin,
                neutralTarget.neutralLowerLayerTemperatureKelvin,
                diagnostics.meanUpperAtmosphereTemperatureKelvin,
                neutralTarget.neutralUpperLayerTemperatureKelvin,
                relativeTotalEnergyError,
                diagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }
    }

    // 2. Superadiabatic heating from below (hot 900 K surface + sensible heat + dry convection, radiation off):
    //    energy flows surface -> lower -> upper conservatively (|deltaE_total| < 1e-6).
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3841ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = false;
        options.enableSolarInsolation = false;
        options.initialMeanTemperatureKelvin = 900.0;
        options.referenceFluidDepthMeters = 2.0;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.002;
        options.atmosphereConfiguration.minimumSurfaceWindSpeedMetersPerSecond = 2.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
        options.atmosphereConfiguration.convectiveAdjustmentTimescaleSeconds = 1800.0;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 300.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 220.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const bool evolved =
            advanceLiveGpuStepsAndSync(graphicsDevice, simulationEngine, worldState, 60, 1.0 / 60.0) &&
            advanceRadiativeTimeJumpsAndSync(graphicsDevice, simulationEngine, worldState, 1, 20.0 * 86400.0);
        simulationEngine.shutdown();
        if (!evolved) {
            return false;
        }

        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        const double totalEnergyError = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
        if (diagnostics.meanUpperAtmosphereTemperatureKelvin <= 260.0 ||
            diagnostics.meanTemperatureKelvin >= 890.0 ||
            totalEnergyError > 1.0e-6 ||
            std::abs(diagnostics.relativeEnergyBudgetDrift) > 1.0e-9) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (bottom-heated convection): surface=%.2f lower=%.2f upper=%.2f "
                "relativeEnergyError=%.3e\n",
                diagnostics.meanTemperatureKelvin,
                diagnostics.meanLowerAtmosphereTemperatureKelvin,
                diagnostics.meanUpperAtmosphereTemperatureKelvin,
                totalEnergyError
            );
            return false;
        }
        std::printf(
            "[test-atmosphere] dry convection (bottom-heated): surface=%.1f K lower=%.1f K upper=%.1f K "
            "relativeEnergyError=%.2e\n",
            diagnostics.meanTemperatureKelvin,
            diagnostics.meanLowerAtmosphereTemperatureKelvin,
            diagnostics.meanUpperAtmosphereTemperatureKelvin,
            totalEnergyError
        );
    }

    // 3. Stably stratified one-sided guard (260 K lower, 240 K upper -> Pi * 260 ~= 190 K < 240 K): zero transfer.
    {
        AtmosphereWorldOptions options{};
        options.randomSeed = 3842ULL;
        options.enablePlanetaryAtmosphere = true;
        options.enableRadiativeCoolingToSpace = false;
        options.enableSolarInsolation = false;
        options.initialMeanTemperatureKelvin = 260.0;
        options.referenceFluidDepthMeters = 1.0;
        options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
        options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
        options.atmosphereConfiguration.convectiveAdjustmentTimescaleSeconds = 0.0;
        options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 260.0;
        options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

        engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
        render::simulation::GpuSimulationEngine simulationEngine;
        if (!simulationEngine.initialize(graphicsDevice, worldState)) {
            return false;
        }
        const bool stepped = advanceRadiativeTimeJumpsAndSync(
            graphicsDevice, simulationEngine, worldState, 1, 3600.0
        );
        simulationEngine.shutdown();
        if (!stepped) {
            return false;
        }
        const auto& diagnostics = worldState.latestPlanetDiagnostics;
        if (std::abs(diagnostics.meanLowerAtmosphereTemperatureKelvin - 260.0) > 1.0e-4 ||
            std::abs(diagnostics.meanUpperAtmosphereTemperatureKelvin - 240.0) > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-atmosphere] FAILED (stably stratified guard): lower=%.4f upper=%.4f\n",
                diagnostics.meanLowerAtmosphereTemperatureKelvin,
                diagnostics.meanUpperAtmosphereTemperatureKelvin
            );
            return false;
        }
    }

    return true;
}

} // namespace derivean::application::test::atmosphere
