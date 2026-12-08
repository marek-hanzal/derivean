#include "SignedSolarDayContractTests.hpp"

#include "astronomy/fn/PlanetaryAstronomy.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

constexpr double orbitalPeriodSeconds = 1.5 * 3600.0;
constexpr double solarDayDurationSeconds = 2.0 * orbitalPeriodSeconds;

bool verifyAbsorbedSolarDose(
    const render::device::GraphicsDevice& graphicsDevice,
    const char* caseName,
    double spinToOrbitRate,
    double startHourAngleRadians,
    double durationSeconds,
    double expectedMeanPositiveCosine
) {
    auto world = engine::world::createInitialSimulationWorld(185ULL);
    auto& configuration = world.planetConfiguration;
    configuration.primaryFluidMaterial = simulation::material::MaterialIdentifier::Water;
    configuration.referenceFluidDepthMeters = 100.0;
    configuration.initialMeanTemperatureKelvin = 290.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.surfaceGravityMetersPerSecondSquared = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    configuration.interiorConfiguration.enableRadiogenicDecay = false;

    const auto& cellDirections = world.planetGrid.cellDirections;
    const auto nearPrimeMeridian = std::max_element(
        cellDirections.begin(), cellDirections.end(),
        [](const auto& first, const auto& second) { return first.coordinateX < second.coordinateX; }
    );
    const auto cellIndex = static_cast<std::size_t>(nearPrimeMeridian - cellDirections.begin());
    const double cellWestLongitudeRadians = std::atan2(nearPrimeMeridian->coordinateZ, nearPrimeMeridian->coordinateX);
    const double cellLatitudeCosine = std::hypot(nearPrimeMeridian->coordinateX, nearPrimeMeridian->coordinateZ);

    auto& orbit = configuration.astronomyConfiguration;
    orbit.enableTidalSpinEvolution = false;
    orbit.axialObliquityRadians = 0.0;
    // At 0.5x and 1.5x the orbital rate, this puts two complete solar days in one production jump of six hours.
    orbit.orbitalPeriodSeconds = orbitalPeriodSeconds;
    orbit.presentSiderealAngularVelocityRadiansPerSecond =
        spinToOrbitRate * (2.0 * std::numbers::pi / orbit.orbitalPeriodSeconds);
    orbit.initialSpinPhaseRadians = cellWestLongitudeRadians + startHourAngleRadians;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, configuration);
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, world)) {
        return false;
    }
    auto* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commandBuffer == nullptr) {
        return false;
    }
    simulationEngine.dispatchRadiativeTimeJump(commandBuffer, world, durationSeconds);
    auto* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    std::vector<engine::gpu::GpuPlanetCellState> planetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleCells;
    if (fence == nullptr || world.completedSimulationSteps != 1U ||
        !simulationEngine.downloadActivePlanetAndMantleStates(planetCells, mantleCells)) {
        return false;
    }

    const double solarConstant = simulation::astronomy::evaluatePlanetaryAstronomy(
        orbit, 0.5 * durationSeconds
    ).solarConstantWattsPerSquareMeter;
    const auto water = simulation::material::getMaterialProperties(simulation::material::MaterialIdentifier::Water);
    const double waterAbsorptivity = 1.0 - simulation::material::computeSurfaceSolarAlbedo(water);
    const double expectedFlux = solarConstant * waterAbsorptivity * cellLatitudeCosine * expectedMeanPositiveCosine;
    const double observedFlux = planetCells[cellIndex].incomingShortwaveFluxWattsPerSquareMeter;
    const double observedDose = (
        static_cast<double>(planetCells[cellIndex].cumulativeAbsorbedSolarDepthTemperature) +
        planetCells[cellIndex].cumulativeAbsorbedSolarDepthTemperatureLow
    ) * water.referenceDensityKilogramsPerCubicMeter * water.specificHeatCapacityJoulesPerKilogramKelvin;

    // 0.5 W/m^2 covers FP32 GPU trigonometry and the amortized energy ledger rounding.
    constexpr double toleranceWattsPerSquareMeter = 0.5;
    const bool passed =
        std::abs(observedFlux - expectedFlux) <= toleranceWattsPerSquareMeter &&
        std::abs(observedDose / durationSeconds - expectedFlux) <= toleranceWattsPerSquareMeter;
    std::printf(
        "[test-gpu] #185 %s spin=%.1fx: flux=%.3f W/m^2 expected=%.3f W/m^2 ledger/duration=%.3f W/m^2 (%s)\n",
        caseName, spinToOrbitRate, observedFlux, expectedFlux, observedDose / durationSeconds, passed ? "PASS" : "FAIL"
    );
    return passed;
}

} // namespace

bool verifySignedSolarDay(const render::device::GraphicsDevice& graphicsDevice) {
    constexpr double pi = std::numbers::pi;
    bool passed = true;
    constexpr std::array spinToOrbitRates{0.5, 1.5};
    for (const double spinToOrbitRate : spinToOrbitRates) {
        // At zero obliquity the solar zenith projection is cos(latitude) * cos(hour angle).
        // Each full revolution integrates the positive half of the cosine to 2 radians (NOAA Zenith Geometry).
        passed = verifyAbsorbedSolarDose(
            graphicsDevice, "two full days", spinToOrbitRate, 0.0, 2.0 * solarDayDurationSeconds, 1.0 / pi
        ) && passed;

        // Both arcs start at 3*pi/8. The forward arc crosses sunset at pi/2. The reverse arc stays lit to -pi/8.
        const bool reverseSolarDay = spinToOrbitRate < 1.0;
        const double quarterDayIntegral = reverseSolarDay
            ? std::sin(3.0 * pi / 8.0) + std::sin(pi / 8.0)
            : 1.0 - std::sin(3.0 * pi / 8.0);
        passed = verifyAbsorbedSolarDose(
            graphicsDevice, "quarter day near sunset", spinToOrbitRate, 3.0 * pi / 8.0, 0.25 * solarDayDurationSeconds,
            quarterDayIntegral / (0.5 * pi)
        ) && passed;

        // From +/-7*pi/8 toward midnight and onward to +/-15*pi/8, only the arc past sunrise contributes.
        const double beforeMidnightRadians = (reverseSolarDay ? -1.0 : 1.0) * (7.0 * pi / 8.0);
        passed = verifyAbsorbedSolarDose(
            graphicsDevice, "half day crossing midnight", spinToOrbitRate, beforeMidnightRadians, 0.5 * solarDayDurationSeconds,
            (1.0 - std::sin(pi / 8.0)) / pi
        ) && passed;
    }
    return passed;
}

} // namespace derivean::application::test
