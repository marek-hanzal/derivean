#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/atmosphere/fn/AtmosphereDiagnosticsClosure.hpp"
#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

int dynamicsFailureCount = 0;

void requireDynamicsCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++dynamicsFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void testAcousticWaveSpeedAndCourantSubstepSchedule() {
    planet::PlanetConfiguration configuration{};
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;
    const auto& atmosphereConfiguration = configuration.atmosphereConfiguration;

    const double gamma = planet::computeAtmosphereAdiabaticIndexGamma(atmosphereConfiguration);
    const double specificGasConstant =
        planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphereConfiguration);
    const double soundSpeed288 = planet::computeAtmosphereAcousticWaveSpeedMetersPerSecond(
        atmosphereConfiguration, 288.0
    );
    const double expectedSoundSpeed288 = std::sqrt(gamma * specificGasConstant * 288.0);

    // Default ~110 km SCVT cell width (~100 km): live 1/60 s and 1 s run in 1 substep;
    // 6-hour and 1-day intervals divide into deterministic CFL-safe substeps whose sum equals requested duration.
    const auto liveFrameSchedule = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration, 100000.0, 1.0 / 60.0, 288.0
    );
    const auto oneSecondSchedule = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration, 100000.0, 1.0, 288.0
    );
    const auto sixHourSchedule = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration, 100000.0, 21600.0, 288.0
    );
    const auto hadeanSchedule = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration, 100000.0, 21600.0, 2250.0
    );

    planet::PlanetConfiguration disabledDynamicsConfiguration = configuration;
    disabledDynamicsConfiguration.atmosphereConfiguration.enableAtmosphericDynamics = false;
    const auto disabledSchedule = planet::computeAtmosphereDynamicsSubstepSchedule(
        disabledDynamicsConfiguration, 100000.0, 3600.0, 288.0
    );

    const double sixHourReconstructed =
        static_cast<double>(sixHourSchedule.substepCount) * sixHourSchedule.substepDeltaSeconds;
    requireDynamicsCondition(
        std::abs(gamma - 1.40038) < 1.0e-3 &&
            std::abs(soundSpeed288 - expectedSoundSpeed288) < 1.0e-12 &&
            soundSpeed288 > 335.0 && soundSpeed288 < 345.0 &&
            liveFrameSchedule.substepCount == 1U &&
            oneSecondSchedule.substepCount == 1U &&
            sixHourSchedule.substepCount > 1U &&
            sixHourSchedule.substepDeltaSeconds <= sixHourSchedule.maximumSafeSubstepSeconds + 1.0e-12 &&
            std::abs(sixHourReconstructed - 21600.0) < 1.0e-9 &&
            hadeanSchedule.substepCount > sixHourSchedule.substepCount &&
            disabledSchedule.substepCount == 0U,
        "#384: Adiabatic sound speed (~340 m/s) and deterministic CFL substep schedule scale cleanly across 60 Hz, sub-daily, and Hadean regimes"
    );
}

void testHydrostaticMountainInitializerAndKineticEnergyClosure() {
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);

    // Seed a 0 .. 8,000 m mountain on bedrockElevationMeters over flat fluidDepthMeters.
    std::uint32_t peakCellIndex = 0U;
    double maximumMountainMeters = -1.0;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double latitudeSine = grid.cellDirections[cellIndex].coordinateY;
        const double longitudeCosine = grid.cellDirections[cellIndex].coordinateX;
        const double mountainMeters =
            8000.0 * std::exp(-8.0 * (latitudeSine * latitudeSine + (1.0 - longitudeCosine)));
        state.bedrockElevationMeters[cellIndex] = mountainMeters;
        if (mountainMeters > maximumMountainMeters) {
            maximumMountainMeters = mountainMeters;
            peakCellIndex = cellIndex;
        }
    }

    constexpr double isothermalTemperatureKelvin = 288.0;
    planet::initializeHydrostaticAtmosphereOverOrography(grid, configuration, isothermalTemperatureKelvin, state);

    const double gpuGravity = static_cast<double>(static_cast<float>(configuration.surfaceGravityMetersPerSecondSquared));
    const double gpuSpecificGasConstant = static_cast<double>(static_cast<float>(
        planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(configuration.atmosphereConfiguration)
    ));
    const double lowerMassFraction = configuration.atmosphereConfiguration.lowerLayerMassFraction;
    double maximumEdgeHydrostaticRatioError = 0.0;
    double maximumVerticalPartitionImbalance = 0.0;
    for (const auto& edge : grid.edges) {
        const std::uint32_t firstIndex = edge.firstCellIndex;
        const std::uint32_t secondIndex = edge.secondCellIndex;
        const double firstElevation =
            static_cast<double>(static_cast<float>(state.bedrockElevationMeters[firstIndex])) +
            static_cast<double>(static_cast<float>(state.fluidDepthMeters[firstIndex]));
        const double secondElevation =
            static_cast<double>(static_cast<float>(state.bedrockElevationMeters[secondIndex])) +
            static_cast<double>(static_cast<float>(state.fluidDepthMeters[secondIndex]));
        const double firstTotalMass =
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[firstIndex] +
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[firstIndex];
        const double secondTotalMass =
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[secondIndex] +
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[secondIndex];
        const double expectedRatio =
            std::exp(-(gpuGravity * (secondElevation - firstElevation)) /
                     (gpuSpecificGasConstant * isothermalTemperatureKelvin));
        const double actualRatio = secondTotalMass / firstTotalMass;
        maximumEdgeHydrostaticRatioError = std::max(
            maximumEdgeHydrostaticRatioError,
            std::abs(actualRatio - expectedRatio) / expectedRatio
        );
        const double verticalExcess = std::abs(
            (1.0 - lowerMassFraction) * state.atmosphereLowerLayerMassKilogramsPerSquareMeter[firstIndex] -
            lowerMassFraction * state.atmosphereUpperLayerMassKilogramsPerSquareMeter[firstIndex]
        );
        maximumVerticalPartitionImbalance = std::max(maximumVerticalPartitionImbalance, verticalExcess);
    }

    const planet::PlanetDiagnostics restDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    // Convert 1.0e5 J/m^2 of lower-layer enthalpy into kinetic energy on cell 0 and verify exact closure.
    const double cell0LowerMass = state.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U];
    const double kineticSpeedMetersPerSecond = 25.0;
    const double momentumMagnitude = cell0LowerMass * kineticSpeedMetersPerSecond;
    const double kineticEnergyPerSquareMeter = 0.5 * cell0LowerMass * kineticSpeedMetersPerSecond * kineticSpeedMetersPerSecond;
    state.atmosphereLowerLayerMomentumComponentX[0U] = momentumMagnitude;
    state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[0U] -= kineticEnergyPerSquareMeter;
    const planet::PlanetDiagnostics dynamicDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    requireDynamicsCondition(
        state.atmosphereLowerLayerMassKilogramsPerSquareMeter[peakCellIndex] > 1500.0 &&
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[peakCellIndex] > 1500.0 &&
            maximumEdgeHydrostaticRatioError < 1.0e-13 &&
            maximumVerticalPartitionImbalance < 1.0e-12 &&
            std::abs(restDiagnostics.relativeAtmosphereMassDrift) < 1.0e-14 &&
            std::abs(restDiagnostics.relativeEnergyBudgetDrift) < 1.0e-14 &&
            std::abs(dynamicDiagnostics.maximumLowerAtmosphereWindSpeedMetersPerSecond - 25.0) < 1.0e-9 &&
            std::abs(dynamicDiagnostics.totalAtmosphereKineticEnergyJoules -
                     grid.cellAreasSquareMeters[0U] * kineticEnergyPerSquareMeter) /
                dynamicDiagnostics.totalAtmosphereKineticEnergyJoules < 1.0e-14 &&
            std::abs(dynamicDiagnostics.relativeEnergyBudgetDrift) < 1.0e-14,
        "#384: Hydrostatic 8 km mountain initializer satisfies exact edge balance (<1e-13) and kinetic-enthalpy closure (<1e-14)"
    );
}

void testAtmosphereDynamicsPassGraphActivation() {
    planet::PlanetConfiguration vacuumConfiguration{};
    planet::PlanetConfiguration radiationOnlyConfiguration{};
    radiationOnlyConfiguration.physicsToggles.enablePlanetaryAtmosphere = true;
    radiationOnlyConfiguration.atmosphereConfiguration.enableAtmosphericDynamics = false;
    planet::PlanetConfiguration fullAtmosphereConfiguration{};
    fullAtmosphereConfiguration.physicsToggles.enablePlanetaryAtmosphere = true;
    fullAtmosphereConfiguration.atmosphereConfiguration.enableAtmosphericDynamics = true;

    const auto vacuumPlan = pipeline::compileProductionSimulationPlan(vacuumConfiguration);
    const auto radiationOnlyPlan = pipeline::compileProductionSimulationPlan(radiationOnlyConfiguration);
    const auto fullPlan = pipeline::compileProductionSimulationPlan(fullAtmosphereConfiguration);

    const bool vacuumClean =
        vacuumPlan.isValid &&
        !vacuumPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereEdgeFlux
        ) &&
        !vacuumPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereCellUpdate
        );
    const bool radiationOnlyClean =
        radiationOnlyPlan.isValid &&
        radiationOnlyPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereRadiation
        ) &&
        !radiationOnlyPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereEdgeFlux
        ) &&
        !radiationOnlyPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereCellUpdate
        );
    const bool fullDynamicsClean =
        fullPlan.isValid &&
        fullPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereRadiation
        ) &&
        fullPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereEdgeFlux
        ) &&
        fullPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            pipeline::SimulationPassIdentifier::PlanetAtmosphereCellUpdate
        ) &&
        fullPlan.planetStepGraph.findPassIndex("planet_atmosphere_edge_flux") <
            fullPlan.planetStepGraph.findPassIndex("planet_atmosphere_cell_update");

    requireDynamicsCondition(
        vacuumClean && radiationOnlyClean && fullDynamicsClean,
        "#384: Pass DAG gates PlanetAtmosphereEdgeFlux and PlanetAtmosphereCellUpdate strictly on enableAtmosphericDynamics"
    );
}

} // namespace

int runPlanetaryAtmosphereDynamicsBoundaryTests();

int runPlanetaryAtmosphereDynamicsContractTests() {
    dynamicsFailureCount = 0;
    testAcousticWaveSpeedAndCourantSubstepSchedule();
    testHydrostaticMountainInitializerAndKineticEnergyClosure();
    testAtmosphereDynamicsPassGraphActivation();
    return dynamicsFailureCount + runPlanetaryAtmosphereDynamicsBoundaryTests();
}

} // namespace derivean::simulation::test
