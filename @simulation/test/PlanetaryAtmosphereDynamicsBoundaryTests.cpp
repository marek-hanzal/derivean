#include "planet/atmosphere/fn/AtmosphereDynamicsContract.hpp"
#include "planet/atmosphere/fn/AtmosphereThermodynamics.hpp"
#include "planet/atmosphere/fn/ComputeAtmosphereDynamicsWaveSpeedBound.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

int boundaryFailureCount = 0;

void requireBoundaryCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++boundaryFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void testSubstepPlannerNeverStretchesAboveSafeLimit() {
    planet::PlanetConfiguration configuration{};
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;
    configuration.atmosphereConfiguration.enableAtmosphericDynamics = true;

    constexpr double minimumCellWidthMeters = 102253.164928;
    constexpr double referenceTemperatureKelvin = 2250.0;
    constexpr double requestedStepDeltaSeconds = 86400.0;

    const auto firstChunk = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration, minimumCellWidthMeters, requestedStepDeltaSeconds, referenceTemperatureKelvin
    );

    double remainingSeconds = requestedStepDeltaSeconds;
    double accumulatedDurationSeconds = 0.0;
    std::uint32_t chunkCount = 0U;
    std::uint32_t totalSubsteps = 0U;
    bool allChunksRespectSafeLimit = true;
    while (remainingSeconds > 1.0e-9 && chunkCount < 16U) {
        const auto chunk = planet::computeAtmosphereDynamicsSubstepSchedule(
            configuration,
            minimumCellWidthMeters,
            remainingSeconds,
            referenceTemperatureKelvin
        );
        if (chunk.substepCount == 0U ||
            chunk.substepDeltaSeconds > chunk.maximumSafeSubstepSeconds * (1.0 + 1.0e-12) ||
            std::abs(
                chunk.scheduledDurationSeconds + chunk.remainingDurationSeconds - remainingSeconds
            ) > 1.0e-9) {
            allChunksRespectSafeLimit = false;
            break;
        }
        accumulatedDurationSeconds += chunk.scheduledDurationSeconds;
        remainingSeconds = chunk.remainingDurationSeconds;
        totalSubsteps += chunk.substepCount;
        ++chunkCount;
    }

    const auto highWindChunk = planet::computeAtmosphereDynamicsSubstepSchedule(
        configuration,
        minimumCellWidthMeters,
        1800.0,
        600.0,
        1250.0
    );

    const bool passed =
        std::abs(firstChunk.maximumSafeSubstepSeconds - 40.860879973) < 1.0e-5 &&
        firstChunk.exceedsSingleDispatchBudget &&
        firstChunk.substepCount == configuration.atmosphereConfiguration.maximumDynamicsSubstepsPerDispatch &&
        firstChunk.totalRequiredSubstepCount == 2115U &&
        firstChunk.substepDeltaSeconds <= firstChunk.maximumSafeSubstepSeconds * (1.0 + 1.0e-12) &&
        firstChunk.substepDeltaSeconds < 41.0 &&
        std::abs(firstChunk.scheduledDurationSeconds + firstChunk.remainingDurationSeconds - requestedStepDeltaSeconds) <
            1.0e-9 &&
        allChunksRespectSafeLimit &&
        chunkCount == 3U &&
        totalSubsteps == 2115U &&
        remainingSeconds <= 1.0e-9 &&
        std::abs(accumulatedDurationSeconds - requestedStepDeltaSeconds) < 1.0e-9 &&
        highWindChunk.maximumSafeSubstepSeconds < 26.0 &&
        highWindChunk.substepDeltaSeconds <= highWindChunk.maximumSafeSubstepSeconds * (1.0 + 1.0e-12) &&
        highWindChunk.substepCount >= 70U;

    requireBoundaryCondition(
        passed,
        "#384: CFL substep planner never stretches dt above maximumSafeSubstepSeconds (2250 K / 86400 s -> 3 chunks, 2115 substeps) and honors high-wind allowance"
    );
}

void testWaveSpeedBoundAndSurfaceGeopotentialAccounting() {
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.initialMeanTemperatureKelvin = 288.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;
    configuration.atmosphereConfiguration.enableAtmosphericDynamics = true;
    configuration.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 288.0;
    configuration.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 288.0;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );

    // Case A: Isothermal hydrostatic 8 km mountain rest -> zero Riemann expansion bound, exact Phi_surface closure.
    planet::PlanetState mountainState = planet::initializePlanetState(grid, configuration);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double distanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        mountainState.bedrockElevationMeters[cellIndex] = 8000.0 * std::exp(-distanceSquared / 0.06);
    }
    planet::initializeHydrostaticAtmosphereOverOrography(grid, configuration, 288.0, mountainState);
    const planet::PlanetDiagnostics mountainDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, mountainState);
    const auto mountainSpeedBound = planet::computeAtmosphereDynamicsWaveSpeedBound(
        grid, configuration, mountainState, mountainDiagnostics, 0.0
    );

    // Case B: Airless planet with northern hemisphere pending outgassing -> captures full vacuum rarefaction bound.
    planet::PlanetConfiguration outgassingConfiguration = configuration;
    outgassingConfiguration.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;
    outgassingConfiguration.initialMeanTemperatureKelvin = 500.0;
    planet::PlanetState outgassingState = planet::initializePlanetState(grid, outgassingConfiguration);
    const double specificHeat = outgassingConfiguration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        if (grid.cellDirections[cellIndex].coordinateY >= 0.0) {
            outgassingState.atmospherePendingOutgassingMassKilogramsPerSquareMeter[cellIndex] = 2500.0;
            outgassingState.atmospherePendingOutgassingEnthalpyJoulesPerSquareMeter[cellIndex] =
                2500.0 * specificHeat * 600.0;
        }
    }
    const planet::PlanetDiagnostics outgassingDiagnostics =
        planet::computePlanetDiagnostics(grid, outgassingConfiguration, outgassingState);
    const auto outgassingSpeedBound = planet::computeAtmosphereDynamicsWaveSpeedBound(
        grid, outgassingConfiguration, outgassingState, outgassingDiagnostics, 0.0
    );

    const double geopotentialBaselineMismatch = std::abs(
        mountainDiagnostics.totalAtmosphereSurfaceGeopotentialEnergyJoules -
        mountainState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules
    ) / std::max(mountainState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules, 1.0);

    const bool passed =
        mountainState.initialTotalAtmosphereSurfaceGeopotentialEnergyJoules > 1.0e21 &&
        geopotentialBaselineMismatch < 1.0e-14 &&
        std::abs(mountainDiagnostics.relativeEnergyBudgetDrift) < 1.0e-14 &&
        mountainSpeedBound.riemannExpansionWindBoundMetersPerSecond < 1.0e-9 &&
        mountainSpeedBound.thermalContrastWindBoundMetersPerSecond < 1.0e-9 &&
        outgassingSpeedBound.referenceTemperatureKelvin >= 600.0 &&
        outgassingSpeedBound.riemannExpansionWindBoundMetersPerSecond > 2000.0 &&
        outgassingSpeedBound.requiredWindSpeedAllowanceMetersPerSecond > 2000.0;

    requireBoundaryCondition(
        passed,
        "#384: Dynamics wave-speed bound vanishes at hydrostatic mountain rest, captures vacuum Riemann expansion (>2000 m/s), and closes surface geopotential"
    );
}

void testPerLayerAndThermalFrontWaveSpeedBounds() {
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.initialMeanTemperatureKelvin = 600.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;
    configuration.atmosphereConfiguration.enableAtmosphericDynamics = true;
    configuration.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    configuration.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 600.0;
    configuration.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 600.0;
    configuration.atmosphereConfiguration.maximumAtmosphereTemperatureKelvin = 6000.0;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, configuration.lloydRelaxationIterations
    );
    const double specificHeat = configuration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;
    auto evaluateHemisphericBound = [&](double northLower, double northUpper, double northTemp,
                                        double southLower, double southUpper, double southTemp) {
        planet::PlanetState state = planet::initializePlanetState(grid, configuration);
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const bool north = (grid.cellDirections[cellIndex].coordinateY >= 0.0);
            const double lowerMass = north ? northLower : southLower;
            const double upperMass = north ? northUpper : southUpper;
            const double temperature = north ? northTemp : southTemp;
            state.bedrockElevationMeters[cellIndex] = 0.0;
            state.fluidDepthMeters[cellIndex] = 10.0;
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerMass;
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperMass;
            state.atmosphereLowerLayerTemperatureKelvin[cellIndex] = (lowerMass > 0.0) ? temperature : 0.0;
            state.atmosphereUpperLayerTemperatureKelvin[cellIndex] = (upperMass > 0.0) ? temperature : 0.0;
            state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerMass * specificHeat * temperature;
            state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperMass * specificHeat * temperature;
        }
        const auto diagnostics = planet::computePlanetDiagnostics(grid, configuration, state);
        return planet::computeAtmosphereDynamicsWaveSpeedBound(grid, configuration, state, diagnostics, 0.0);
    };

    const auto swapBound = evaluateHemisphericBound(2500.0, 0.0, 600.0, 0.0, 2500.0, 600.0);
    const auto thermalBound = evaluateHemisphericBound(5000.0, 5000.0, 3000.0, 5000.0, 5000.0, 100.0);
    const auto calmBound = evaluateHemisphericBound(1250.0, 1250.0, 600.0, 1250.0, 1250.0, 600.0);

    const bool passed =
        swapBound.riemannExpansionWindBoundMetersPerSecond > 2000.0 &&
        swapBound.requiredWindSpeedAllowanceMetersPerSecond > 2000.0 &&
        thermalBound.referenceTemperatureKelvin >= 3000.0 &&
        thermalBound.riemannExpansionWindBoundMetersPerSecond > 2000.0 &&
        thermalBound.requiredWindSpeedAllowanceMetersPerSecond > 2500.0 &&
        calmBound.riemannExpansionWindBoundMetersPerSecond < 1.0e-9 &&
        std::abs(calmBound.requiredWindSpeedAllowanceMetersPerSecond - 100.0) < 1.0e-9;

    requireBoundaryCondition(
        passed,
        "#384: Per-layer pressure & thermal front CFL wave-speed bound captures layer-swap and 3000K/100K fronts while keeping calm control at 100 m/s"
    );
}

} // namespace

int runPlanetaryAtmosphereContrastBoundTests();

int runPlanetaryAtmosphereDynamicsBoundaryTests() {
    boundaryFailureCount = 0;
    testSubstepPlannerNeverStretchesAboveSafeLimit();
    testWaveSpeedBoundAndSurfaceGeopotentialAccounting();
    testPerLayerAndThermalFrontWaveSpeedBounds();
    return boundaryFailureCount + runPlanetaryAtmosphereContrastBoundTests();
}

} // namespace derivean::simulation::test
