#pragma once

#include "material/type/MaterialIdentifier.hpp"
#include "planet/type/PlanetAtmosphereConfiguration.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <cstdint>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::simulation {
class GpuSimulationEngine;
}

namespace derivean::application::test::atmosphere {

constexpr double julianYearSeconds = 365.25 * 86400.0;

struct AtmosphereWorldOptions {
    std::uint64_t randomSeed = 383ULL;
    bool enablePlanetaryAtmosphere = true;
    bool enableRadiativeCoolingToSpace = true;
    bool enableSolarInsolation = false;
    bool enableInteriorGeothermalHeat = false;
    bool enableRadiogenicDecay = false;
    bool enableMantleConvectionAndPlumes = false;
    bool enableDifferentiationAndIsostasy = false;
    bool enableTidalSpinEvolution = false;
    double initialMeanTemperatureKelvin = 400.0;
    double referenceFluidDepthMeters = 1.0;
    double spaceBackgroundTemperatureKelvin = 2.7255;
    double axialObliquityRadians = 0.0;
    double presentSolarConstantWattsPerSquareMeter = 1361.0;
    double initialEpochYears = 0.0;
    simulation::material::MaterialIdentifier primaryFluidMaterial =
        simulation::material::makeMoltenMaterial(simulation::material::MaterialIdentifier::Peridotite);
    simulation::planet::PlanetAtmosphereConfiguration atmosphereConfiguration{};
};

engine::world::SimulationWorldState createAtmosphereContractWorld(
    const AtmosphereWorldOptions& options
);

bool advanceLiveGpuStepsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int stepCount,
    double stepDeltaSeconds
);

bool advanceAtmosphereDynamicsStepsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int stepCount,
    double stepDeltaSeconds
);

bool advanceRadiativeTimeJumpsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    int jumpCount,
    double jumpDeltaSeconds
);

bool advanceOrbitalWarpYearsAndSync(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& worldState,
    double durationYears,
    std::uint32_t maximumMacroStepsPerFrame = 256U
);

double computeSurfaceAndAtmosphereNormalizedEnergyResidual(
    const engine::world::SimulationWorldState& worldState
) noexcept;

bool verifyAtmosphereVacuumLimit(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereSevenTermClosure(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereGreenhouseEquilibrium(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereColdStartEquilibrium(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereRestHoldAndSensibleHeat(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereSensiblePhaseCrossing(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereDryConvectiveAdjustment(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereOutgassingChannel(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereWellBalancedMountain(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereHorizontalInterfaceMountainRest(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereBaroclinicShearStability(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereAdiabaticCompressionAndExpansion(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereCoriolisInertialConservation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmospherePerLayerAndThermalFrontCourantBounds(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereTelemetryReplacementAndResetEquivalence(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereDynamicConservation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyCoupledSolarRadiativeDynamicsClosure(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereDynamicsMultiChunkBudget(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereGlobalCirculationAndRotation(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereDynamicsNullFenceRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyAtmosphereDynamicsRejectionRollback(const render::device::GraphicsDevice& graphicsDevice);
bool verifyDesktopTelemetryPathRejectedStepAtomicity(const render::device::GraphicsDevice& graphicsDevice);

} // namespace derivean::application::test::atmosphere
