#include "atmosphere/fixture/AtmosphereTestFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <limits>
#include <numbers>

namespace derivean::application::test::atmosphere {

namespace {

struct RawAtmosphereEnergyBreakdown {
    double enthalpyJoules = 0.0;
    double kineticJoules = 0.0;
    double surfaceGeopotentialJoules = 0.0;
    double totalPhysicalEnergyJoules = 0.0;
};

RawAtmosphereEnergyBreakdown computeRawAtmospherePhysicalEnergy(
    const simulation::sphere::VoronoiSphereGrid& grid,
    const simulation::planet::PlanetConfiguration& configuration,
    const simulation::planet::PlanetState& state
) noexcept {
    RawAtmosphereEnergyBreakdown breakdown{};
    const double gravity = std::max(configuration.surfaceGravityMetersPerSecondSquared, 0.0);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double surfaceElevationMeters =
            static_cast<double>(static_cast<float>(state.bedrockElevationMeters[cellIndex])) +
            std::max(static_cast<double>(static_cast<float>(state.fluidDepthMeters[cellIndex])), 0.0);
        const double lowerKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            lowerMass,
            state.atmosphereLowerLayerMomentumComponentX[cellIndex],
            state.atmosphereLowerLayerMomentumComponentY[cellIndex],
            state.atmosphereLowerLayerMomentumComponentZ[cellIndex]
        );
        const double upperKinetic = simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
            upperMass,
            state.atmosphereUpperLayerMomentumComponentX[cellIndex],
            state.atmosphereUpperLayerMomentumComponentY[cellIndex],
            state.atmosphereUpperLayerMomentumComponentZ[cellIndex]
        );
        breakdown.enthalpyJoules += cellArea * (
            state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] +
            state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex]
        );
        breakdown.kineticJoules += cellArea * (lowerKinetic + upperKinetic);
        breakdown.surfaceGeopotentialJoules += cellArea * (lowerMass + upperMass) * gravity * surfaceElevationMeters;
    }
    breakdown.totalPhysicalEnergyJoules =
        breakdown.enthalpyJoules + breakdown.kineticJoules + breakdown.surfaceGeopotentialJoules;
    return breakdown;
}

bool runCrossPolarAdiabaticFlowCase(
    const render::device::GraphicsDevice& graphicsDevice,
    bool includeMountainRidge
) {
    constexpr double baselineTemperatureKelvin = 290.0;
    AtmosphereWorldOptions options{};
    options.randomSeed = 3842ULL;
    options.enablePlanetaryAtmosphere = true;
    options.enableRadiativeCoolingToSpace = false;
    options.enableSolarInsolation = false;
    options.initialMeanTemperatureKelvin = baselineTemperatureKelvin;
    options.referenceFluidDepthMeters = 10.0;
    options.atmosphereConfiguration.enableAtmosphericDynamics = true;
    options.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    options.atmosphereConfiguration.enableDryConvectiveAdjustment = true;
    options.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = baselineTemperatureKelvin;
    options.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 240.0;

    engine::world::SimulationWorldState worldState = createAtmosphereContractWorld(options);
    const auto& grid = worldState.planetGrid;
    const double specificHeat = options.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        worldState.initialPlanetState.bedrockElevationMeters[cellIndex] = includeMountainRidge
            ? (4000.0 * std::max(0.0, direction.coordinateX * direction.coordinateZ))
            : 0.0;
    }
    simulation::planet::initializeHydrostaticAtmosphereOverOrography(
        grid, worldState.planetConfiguration, baselineTemperatureKelvin, worldState.initialPlanetState
    );

    constexpr double crossPolarSpeedMetersPerSecond = 35.0;
    double initialKineticEnergyJoules = 0.0;
    double initialLowerThermalEnergyJoules = 0.0;
    double initialUpperThermalEnergyJoules = 0.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double cellArea = grid.cellAreasSquareMeters[cellIndex];
        const double velocityY = -crossPolarSpeedMetersPerSecond * direction.coordinateZ;
        const double velocityZ = crossPolarSpeedMetersPerSecond * direction.coordinateY;
        const double lowerMass = worldState.initialPlanetState.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = worldState.initialPlanetState.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double thermalPerturbationKelvin = 20.0 * (1.0 - direction.coordinateY * direction.coordinateY);
        const double lowerTemperature = baselineTemperatureKelvin + thermalPerturbationKelvin;
        const double upperTemperature = 235.0 + 0.5 * thermalPerturbationKelvin;

        worldState.initialPlanetState.atmosphereLowerLayerTemperatureKelvin[cellIndex] = lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerTemperatureKelvin[cellIndex] = upperTemperature;
        worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            lowerMass * specificHeat * lowerTemperature;
        worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            upperMass * specificHeat * upperTemperature;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentX[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentY[cellIndex] = lowerMass * velocityY;
        worldState.initialPlanetState.atmosphereLowerLayerMomentumComponentZ[cellIndex] = lowerMass * velocityZ;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentX[cellIndex] = 0.0;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentY[cellIndex] = upperMass * velocityY;
        worldState.initialPlanetState.atmosphereUpperLayerMomentumComponentZ[cellIndex] = upperMass * velocityZ;

        initialLowerThermalEnergyJoules +=
            cellArea * worldState.initialPlanetState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex];
        initialUpperThermalEnergyJoules +=
            cellArea * worldState.initialPlanetState.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex];
        initialKineticEnergyJoules += cellArea * (
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                lowerMass, 0.0, lowerMass * velocityY, lowerMass * velocityZ
            ) +
            simulation::planet::computeAtmosphereLayerKineticEnergyJoulesPerSquareMeter(
                upperMass, 0.0, upperMass * velocityY, upperMass * velocityZ
            )
        );
    }
    worldState.initialPlanetState.initialTotalLowerAtmosphereThermalEnergyJoules = initialLowerThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalUpperAtmosphereThermalEnergyJoules = initialUpperThermalEnergyJoules;
    worldState.initialPlanetState.initialTotalAtmosphereKineticEnergyJoules = initialKineticEnergyJoules;
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        grid, worldState.planetConfiguration, worldState.initialPlanetState
    );

    const RawAtmosphereEnergyBreakdown initialRawEnergy =
        computeRawAtmospherePhysicalEnergy(grid, worldState.planetConfiguration, worldState.initialPlanetState);

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }
    const bool evolved = advanceAtmosphereDynamicsStepsAndSync(
        graphicsDevice, simulationEngine, worldState, 8, 21600.0
    );
    simulationEngine.shutdown();
    if (!evolved) {
        return false;
    }

    const auto& state = worldState.currentPlanetState;
    const auto& diagnostics = worldState.latestPlanetDiagnostics;
    const RawAtmosphereEnergyBreakdown finalRawEnergy =
        computeRawAtmospherePhysicalEnergy(grid, worldState.planetConfiguration, state);
    const double globalMeanColumnMass =
        diagnostics.totalAtmosphereMassKilograms / grid.totalSurfaceAreaSquareMeters;
    const double polarSineThreshold = std::sin(80.0 * std::numbers::pi / 180.0);
    double maximumPolarColumnMass = 0.0;
    double minimumPolarColumnMass = std::numeric_limits<double>::max();
    std::uint32_t polarCellCount = 0U;
    bool allFiniteAndPositive = true;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double lowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex];
        const double upperMass = state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double columnMass = lowerMass + upperMass;
        if (!std::isfinite(columnMass) || lowerMass <= 0.0 || upperMass <= 0.0 ||
            !std::isfinite(state.atmosphereLowerLayerTemperatureKelvin[cellIndex]) ||
            !std::isfinite(state.atmosphereUpperLayerTemperatureKelvin[cellIndex])) {
            allFiniteAndPositive = false;
            break;
        }
        if (std::abs(grid.cellDirections[cellIndex].coordinateY) >= polarSineThreshold) {
            maximumPolarColumnMass = std::max(maximumPolarColumnMass, columnMass);
            minimumPolarColumnMass = std::min(minimumPolarColumnMass, columnMass);
            ++polarCellCount;
        }
    }

    const double polarMaximumRatio = maximumPolarColumnMass / std::max(globalMeanColumnMass, 1.0);
    const double polarMinimumRatio = minimumPolarColumnMass / std::max(globalMeanColumnMass, 1.0);
    const double kineticLossJoules = initialRawEnergy.kineticJoules - finalRawEnergy.kineticJoules;
    const double thermalGainJoules = finalRawEnergy.enthalpyJoules - initialRawEnergy.enthalpyJoules;
    const double geopotentialChangeJoules =
        finalRawEnergy.surfaceGeopotentialJoules - initialRawEnergy.surfaceGeopotentialJoules;
    const double rawTotalEnergyRelativeDrift =
        (finalRawEnergy.totalPhysicalEnergyJoules - initialRawEnergy.totalPhysicalEnergyJoules) /
        std::max(initialRawEnergy.totalPhysicalEnergyJoules, 1.0);
    const double dissipationClosureError =
        std::abs((thermalGainJoules + geopotentialChangeJoules) - kineticLossJoules) /
        std::max(initialRawEnergy.totalPhysicalEnergyJoules, 1.0);
    const double surfaceAtmosphereResidual = std::abs(computeSurfaceAndAtmosphereNormalizedEnergyResidual(worldState));
    const double courantLimit = worldState.planetConfiguration.atmosphereConfiguration.maximumAtmosphereCourantNumber;
    const char* caseLabel = includeMountainRidge ? "mountain" : "flat";

    const bool passed =
        allFiniteAndPositive &&
        polarCellCount > 0U &&
        polarMaximumRatio < 1.5 &&
        polarMinimumRatio > 0.5 &&
        diagnostics.maximumUpperAtmosphereWindSpeedMetersPerSecond > 5.0 &&
        kineticLossJoules > 0.0 &&
        thermalGainJoules > 0.0 &&
        (!includeMountainRidge || std::abs(geopotentialChangeJoules) > 1.0e19) &&
        diagnostics.totalAtmosphereSurfaceGeopotentialWorkJoules == 0.0 &&
        diagnostics.atmosphereCourantFriedrichsLewyNumber <= courantLimit + 1.0e-6 &&
        std::abs(rawTotalEnergyRelativeDrift) < 1.0e-9 &&
        dissipationClosureError < 1.0e-9 &&
        std::abs(diagnostics.relativeAtmosphereMassDrift) < 1.0e-8 &&
        std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-9 &&
        surfaceAtmosphereResidual < 1.0e-8;
    if (!passed) {
        std::fprintf(
            stderr,
            "[test-atmosphere-dynamics] FAILED (cross-polar %s): finite=%d polar=%.3f..%.3f dK=%.3e dH=%.3e "
            "dPhi=%.3e rawDrift=%.3e diagDrift=%.3e cfl=%.4f\n",
            caseLabel, allFiniteAndPositive ? 1 : 0, polarMinimumRatio, polarMaximumRatio, kineticLossJoules,
            thermalGainJoules, geopotentialChangeJoules, rawTotalEnergyRelativeDrift,
            diagnostics.relativeEnergyBudgetDrift, diagnostics.atmosphereCourantFriedrichsLewyNumber
        );
        return false;
    }

    std::printf(
        "[test-atmosphere-dynamics] cross-polar flow (%s, +2d): polarMassRatio=%.3f..%.3f dPhi=%+.3e J "
        "dragHeat=%.3e J rawEnergyDrift=%+.2e massDrift=%+.2e\n",
        caseLabel, polarMinimumRatio, polarMaximumRatio, geopotentialChangeJoules, thermalGainJoules,
        rawTotalEnergyRelativeDrift, diagnostics.relativeAtmosphereMassDrift
    );
    return true;
}

} // namespace

bool verifyAtmosphereDynamicConservation(const render::device::GraphicsDevice& graphicsDevice) {
    return runCrossPolarAdiabaticFlowCase(graphicsDevice, true) &&
           runCrossPolarAdiabaticFlowCase(graphicsDevice, false) &&
           verifyCoupledSolarRadiativeDynamicsClosure(graphicsDevice);
}

} // namespace derivean::application::test::atmosphere
