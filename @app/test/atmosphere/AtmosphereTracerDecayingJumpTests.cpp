#include "atmosphere/AtmosphereTracerContractTests.hpp"

#include "atmosphere/fixture/AtmosphereTestFixture.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::application::test::atmosphere {

bool verifyAtmosphereTracerDecayingJumpQuadrature(const render::device::GraphicsDevice& graphicsDevice) {
    AtmosphereWorldOptions options{};
    options.randomSeed = 3858ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = true;
    options.initialMeanTemperatureKelvin = 300.0;
    options.referenceFluidDepthMeters = 200.0;
    options.atmosphereConfiguration.shortwaveOpticalDepth = 0.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = false;
    options.atmosphereConfiguration.enableAtmosphericTracerTransport = true;
    options.atmosphereConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 0.0;
    options.atmosphereConfiguration.upperLayerTracerRemovalTimescaleSeconds = julianYearSeconds;

    const double extinctionCrossSection =
        options.atmosphereConfiguration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram;
    constexpr double initialOpticalDepth = 2.0;
    const double initialUpperMass = initialOpticalDepth / extinctionCrossSection;
    const double expectedTimeAveragedTransmittance =
        simulation::planet::computeTimeAveragedBeerLambertSolarTransmittance(
            options.atmosphereConfiguration, 0.0, initialUpperMass, julianYearSeconds
        );

    engine::world::SimulationWorldState controlWorld = createAtmosphereContractWorld(options);
    engine::world::SimulationWorldState decayingWorld = createAtmosphereContractWorld(options);
    double totalInitialTracerMass = 0.0;
    double totalInitialTracerEnthalpy = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < decayingWorld.planetGrid.totalCellCount; ++cellIndex) {
        const double cellArea = decayingWorld.planetGrid.cellAreasSquareMeters[cellIndex];
        const double enthalpy = initialUpperMass * 4.0e5;
        decayingWorld.initialPlanetState
            .atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[cellIndex] = initialUpperMass;
        decayingWorld.initialPlanetState
            .atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[cellIndex] = enthalpy;
        totalInitialTracerMass += cellArea * initialUpperMass;
        totalInitialTracerEnthalpy += cellArea * enthalpy;
    }
    decayingWorld.initialPlanetState.initialTotalAtmosphereTracerMassKilograms = totalInitialTracerMass;
    decayingWorld.initialPlanetState.initialTotalAtmosphereTracerEnthalpyJoules = totalInitialTracerEnthalpy;
    decayingWorld.currentPlanetState = decayingWorld.initialPlanetState;
    decayingWorld.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        decayingWorld.planetGrid, decayingWorld.planetConfiguration, decayingWorld.initialPlanetState
    );

    render::simulation::GpuSimulationEngine controlEngine;
    render::simulation::GpuSimulationEngine decayingEngine;
    if (!controlEngine.initialize(graphicsDevice, controlWorld) ||
        !decayingEngine.initialize(graphicsDevice, decayingWorld)) {
        controlEngine.shutdown();
        decayingEngine.shutdown();
        return false;
    }
    const bool jumped =
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, controlEngine, controlWorld, 1, julianYearSeconds) &&
        advanceRadiativeTimeJumpsAndSync(graphicsDevice, decayingEngine, decayingWorld, 1, julianYearSeconds);
    controlEngine.shutdown();
    decayingEngine.shutdown();
    if (!jumped) {
        return false;
    }

    const auto& decayingDiagnostics = decayingWorld.latestPlanetDiagnostics;
    const double measuredTransmittance =
        decayingDiagnostics.totalAbsorbedSolarEnergyJoules /
        std::max(controlWorld.latestPlanetDiagnostics.totalAbsorbedSolarEnergyJoules, 1.0);
    const double transmittanceError = std::abs(measuredTransmittance - expectedTimeAveragedTransmittance);
    const double remainingFraction =
        decayingDiagnostics.totalUpperAtmosphereSuspendedTracerMassKilograms / std::max(totalInitialTracerMass, 1.0);
    const double expectedRemainingFraction = std::exp(-1.0);
    const double decayError = std::abs(remainingFraction - expectedRemainingFraction);
    const bool passed =
        transmittanceError < 1.0e-4 &&
        decayError < 1.0e-5 &&
        std::abs(decayingDiagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        std::abs(decayingDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-12 &&
        std::abs(decayingDiagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-12;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-tracer] FAILED (decaying Beer-Lambert +1y): transmittance=%.6f/%.6f "
            "remaining=%.6f/%.6f energyDrift=%.2e tracerDrift=%.2e/%.2e\n",
            measuredTransmittance, expectedTimeAveragedTransmittance,
            remainingFraction, expectedRemainingFraction,
            decayingDiagnostics.relativeEnergyBudgetDrift,
            decayingDiagnostics.relativeAtmosphereTracerMassDrift,
            decayingDiagnostics.relativeAtmosphereTracerEnthalpyDrift
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-tracer] decaying aerosol jump (+1y, tau0=2): transmittance=%.6f (expected=%.6f) "
        "remaining=%.5f tracerDrift=%+.2e\n",
        measuredTransmittance, expectedTimeAveragedTransmittance,
        remainingFraction, decayingDiagnostics.relativeAtmosphereTracerMassDrift
    );
    return true;
}

} // namespace derivean::application::test::atmosphere
