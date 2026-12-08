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

int contrastBoundFailureCount = 0;

void requireContrastCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++contrastBoundFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

planet::AtmosphereDynamicsWaveSpeedBound evaluateHorizontalInterfaceMountainBound(
    const sphere::VoronoiSphereGrid& grid,
    const planet::PlanetConfiguration& configuration,
    double horizontalInterfaceElevationMeters
) {
    constexpr double uniformTemperatureKelvin = 288.0;
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const auto& direction = grid.cellDirections[cellIndex];
        const double distanceSquared =
            (direction.coordinateX - 1.0) * (direction.coordinateX - 1.0) +
            direction.coordinateY * direction.coordinateY +
            direction.coordinateZ * direction.coordinateZ;
        state.bedrockElevationMeters[cellIndex] = 8000.0 * std::exp(-distanceSquared / 0.06);
        state.fluidDepthMeters[cellIndex] = 10.0;
    }
    planet::initializeHydrostaticAtmosphereOverOrography(grid, configuration, uniformTemperatureKelvin, state);

    const auto& atmosphere = configuration.atmosphereConfiguration;
    const double gpuGravity =
        static_cast<double>(static_cast<float>(configuration.surfaceGravityMetersPerSecondSquared));
    const double gpuGasConstant = static_cast<double>(static_cast<float>(
        planet::computeAtmosphereSpecificGasConstantJoulesPerKilogramKelvin(atmosphere)
    ));
    const double gpuSpecificHeat = static_cast<double>(static_cast<float>(
        atmosphere.specificHeatCapacityJoulesPerKilogramKelvin
    ));
    const double referenceColumnMass = atmosphere.initialReferenceSurfacePressurePascals / gpuGravity;
    const double constantUpperMass = referenceColumnMass * std::exp(
        -(gpuGravity * horizontalInterfaceElevationMeters) / (gpuGasConstant * uniformTemperatureKelvin)
    );

    for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
        const double totalMass =
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] +
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex];
        const double lowerMass = totalMass - constantUpperMass;
        state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerMass;
        state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = constantUpperMass;
        state.atmosphereLowerLayerTemperatureKelvin[cellIndex] = uniformTemperatureKelvin;
        state.atmosphereUpperLayerTemperatureKelvin[cellIndex] = uniformTemperatureKelvin;
        state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            lowerMass * gpuSpecificHeat * uniformTemperatureKelvin;
        state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] =
            constantUpperMass * gpuSpecificHeat * uniformTemperatureKelvin;
    }
    const auto diagnostics = planet::computePlanetDiagnostics(grid, configuration, state);
    return planet::computeAtmosphereDynamicsWaveSpeedBound(grid, configuration, state, diagnostics, 0.0);
}

void testPositiveThinLayerAndHorizontalInterfaceWaveSpeedBounds() {
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.initialMeanTemperatureKelvin = 288.0;
    configuration.initialWaveAmplitudeMeters = 0.0;
    configuration.initialTemperatureAnomalyKelvin = 0.0;
    configuration.referenceFluidDepthMeters = 10.0;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.astronomyConfiguration.enableSolarInsolation = false;
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;
    configuration.atmosphereConfiguration.enableAtmosphericDynamics = true;
    configuration.atmosphereConfiguration.sensibleHeatTransferCoefficient = 0.0;
    configuration.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 288.0;
    configuration.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 288.0;
    configuration.atmosphereConfiguration.maximumAtmosphereTemperatureKelvin = 6000.0;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, configuration.lloydRelaxationIterations
    );

    const auto horizontalTwelveKilometers = evaluateHorizontalInterfaceMountainBound(grid, configuration, 12000.0);
    const auto horizontalThirtyKilometers = evaluateHorizontalInterfaceMountainBound(grid, configuration, 30000.0);

    planet::PlanetConfiguration frontConfiguration = configuration;
    frontConfiguration.initialMeanTemperatureKelvin = 600.0;
    frontConfiguration.atmosphereConfiguration.initialLowerLayerTemperatureKelvin = 600.0;
    frontConfiguration.atmosphereConfiguration.initialUpperLayerTemperatureKelvin = 600.0;
    const double specificHeat = frontConfiguration.atmosphereConfiguration.specificHeatCapacityJoulesPerKilogramKelvin;

    auto evaluateFront = [&](double northLower, double northUpper, double northTemperature,
                             double southLower, double southUpper, double southTemperature) {
        planet::PlanetState state = planet::initializePlanetState(grid, frontConfiguration);
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const bool isNorth = (grid.cellDirections[cellIndex].coordinateY >= 0.0);
            const double lowerMass = isNorth ? northLower : southLower;
            const double upperMass = isNorth ? northUpper : southUpper;
            const double temperature = isNorth ? northTemperature : southTemperature;
            state.bedrockElevationMeters[cellIndex] = 0.0;
            state.fluidDepthMeters[cellIndex] = 10.0;
            state.atmosphereLowerLayerMassKilogramsPerSquareMeter[cellIndex] = lowerMass;
            state.atmosphereUpperLayerMassKilogramsPerSquareMeter[cellIndex] = upperMass;
            state.atmosphereLowerLayerTemperatureKelvin[cellIndex] = (lowerMass > 0.0) ? temperature : 0.0;
            state.atmosphereUpperLayerTemperatureKelvin[cellIndex] = (upperMass > 0.0) ? temperature : 0.0;
            state.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[cellIndex] = lowerMass * specificHeat * temperature;
            state.atmosphereUpperLayerEnthalpyJoulesPerSquareMeter[cellIndex] = upperMass * specificHeat * temperature;
        }
        const auto diagnostics = planet::computePlanetDiagnostics(grid, frontConfiguration, state);
        return planet::computeAtmosphereDynamicsWaveSpeedBound(grid, frontConfiguration, state, diagnostics, 0.0);
    };

    const auto thinPointOneSwap = evaluateFront(2499.9, 0.1, 600.0, 0.1, 2499.9, 600.0);
    const auto thinOneSwap = evaluateFront(2499.0, 1.0, 600.0, 1.0, 2499.0, 600.0);
    const auto thinUpperAsymmetric = evaluateFront(2500.0, 0.1, 600.0, 2500.0, 2500.0, 600.0);
    const auto hotBaroclinicRatio = evaluateFront(2340.0, 160.0, 3000.0, 160.0, 2340.0, 3000.0);

    const bool passed =
        horizontalTwelveKilometers.riemannExpansionWindBoundMetersPerSecond < 1.0e-9 &&
        std::abs(horizontalTwelveKilometers.requiredWindSpeedAllowanceMetersPerSecond - 100.0) < 1.0e-9 &&
        horizontalThirtyKilometers.riemannExpansionWindBoundMetersPerSecond < 1.0e-9 &&
        std::abs(horizontalThirtyKilometers.requiredWindSpeedAllowanceMetersPerSecond - 100.0) < 1.0e-9 &&
        thinPointOneSwap.riemannExpansionWindBoundMetersPerSecond > 1800.0 &&
        thinPointOneSwap.requiredWindSpeedAllowanceMetersPerSecond > 2200.0 &&
        thinOneSwap.riemannExpansionWindBoundMetersPerSecond > 1500.0 &&
        thinOneSwap.requiredWindSpeedAllowanceMetersPerSecond > 1900.0 &&
        thinUpperAsymmetric.riemannExpansionWindBoundMetersPerSecond > 1800.0 &&
        thinUpperAsymmetric.requiredWindSpeedAllowanceMetersPerSecond > 2200.0 &&
        hotBaroclinicRatio.referenceTemperatureKelvin >= 3000.0 &&
        hotBaroclinicRatio.riemannExpansionWindBoundMetersPerSecond > 1600.0 &&
        hotBaroclinicRatio.requiredWindSpeedAllowanceMetersPerSecond > 1900.0;

    requireContrastCondition(
        passed,
        "#384: Positive thin-layer/baroclinic fronts bounded (>1500..2200 m/s) while 12 km & 30 km horizontal-interface mountain rests vanish (<1e-9 m/s)"
    );
}

} // namespace

int runPlanetaryAtmosphereContrastBoundTests() {
    contrastBoundFailureCount = 0;
    testPositiveThinLayerAndHorizontalInterfaceWaveSpeedBounds();
    return contrastBoundFailureCount;
}

} // namespace derivean::simulation::test
