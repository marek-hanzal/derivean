#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::simulation::test {

namespace {

int stateFailureCount = 0;

void requireStateCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++stateFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

void testPlanetInitializationDiagnosticsOutgassingAndPassDag() {
    planet::PlanetConfiguration baseConfiguration{};
    baseConfiguration.targetCellSpacingKilometers = 440.0;
    baseConfiguration.lloydRelaxationIterations = 8U;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        baseConfiguration.targetCellSpacingKilometers,
        baseConfiguration.planetRadiusMeters,
        baseConfiguration.lloydRelaxationIterations
    );

    const planet::PlanetState vacuumState = planet::initializePlanetState(grid, baseConfiguration);
    const planet::PlanetDiagnostics vacuumDiagnostics =
        planet::computePlanetDiagnostics(grid, baseConfiguration, vacuumState);

    planet::PlanetConfiguration zeroPressureConfiguration = baseConfiguration;
    zeroPressureConfiguration.physicsToggles.enablePlanetaryAtmosphere = true;
    zeroPressureConfiguration.atmosphereConfiguration.initialReferenceSurfacePressurePascals = 0.0;
    const planet::PlanetState zeroPressureState = planet::initializePlanetState(grid, zeroPressureConfiguration);

    planet::PlanetConfiguration atmosphereConfiguration = baseConfiguration;
    atmosphereConfiguration.physicsToggles.enablePlanetaryAtmosphere = true;
    planet::PlanetState atmosphereState = planet::initializePlanetState(grid, atmosphereConfiguration);
    const planet::PlanetDiagnostics atmosphereDiagnostics =
        planet::computePlanetDiagnostics(grid, atmosphereConfiguration, atmosphereState);
    const planet::PlanetCellSample cellSample =
        planet::samplePlanetCellByIndex(grid, atmosphereConfiguration, atmosphereState, 0U);

    // Simulate a conservative per-cell outgassing credit and mixed vacuum->outgassing + partial-outgassing ledgers.
    const double injectedMassPerSquareMeter = 250.0;
    const double injectedEnthalpyPerSquareMeter = 250.0 * 1004.0 * 600.0;
    const double cellZeroSurfaceGeopotentialJoulesPerKilogram =
        atmosphereConfiguration.surfaceGravityMetersPerSecondSquared *
        (static_cast<double>(static_cast<float>(atmosphereState.bedrockElevationMeters[0U])) +
         static_cast<double>(static_cast<float>(atmosphereState.fluidDepthMeters[0U])));
    atmosphereState.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U] += injectedMassPerSquareMeter;
    atmosphereState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[0U] += injectedEnthalpyPerSquareMeter;
    atmosphereState.atmosphereCumulativeOutgassedMassKilogramsPerSquareMeter[0U] += injectedMassPerSquareMeter;
    atmosphereState.atmosphereCumulativeOutgassedEnthalpyJoulesPerSquareMeter[0U] += injectedEnthalpyPerSquareMeter;
    atmosphereState.atmosphereCumulativeOutgassedSurfaceGeopotentialJoulesPerSquareMeter[0U] +=
        injectedMassPerSquareMeter * cellZeroSurfaceGeopotentialJoulesPerKilogram;
    // Prior vacuum radiation on cell 1 plus active-atmosphere TOA radiation/solar on cell 0 with non-zero cached scalars.
    const double priorVacuumRadiatedDepthTemperature = 2.0;
    const double priorVacuumSolarDepthTemperature = 0.5;
    const double atmosphericRadiatedEnergyPerSquareMeter = 1.0e8;
    const double atmosphericSolarEnergyPerSquareMeter = 3.0e7;
    atmosphereState.cumulativeRadiatedEnergyJoules = 1.0;
    atmosphereState.cumulativeAbsorbedSolarEnergyJoules = 1.0;
    atmosphereState.depthTemperatureProduct[1U] -=
        (priorVacuumRadiatedDepthTemperature - priorVacuumSolarDepthTemperature);
    atmosphereState.cumulativeRadiatedDepthTemperature[1U] += priorVacuumRadiatedDepthTemperature;
    atmosphereState.cumulativeAbsorbedSolarDepthTemperature[1U] += priorVacuumSolarDepthTemperature;
    atmosphereState.atmosphereLowerLayerEnthalpyJoulesPerSquareMeter[0U] -=
        (atmosphericRadiatedEnergyPerSquareMeter - atmosphericSolarEnergyPerSquareMeter);
    atmosphereState.atmosphereCumulativeTopOfAtmosphereRadiatedJoulesPerSquareMeter[0U] +=
        atmosphericRadiatedEnergyPerSquareMeter;
    atmosphereState.atmosphereCumulativeTopOfAtmosphereAbsorbedSolarJoulesPerSquareMeter[0U] +=
        atmosphericSolarEnergyPerSquareMeter;
    const planet::PlanetDiagnostics outgassedDiagnostics =
        planet::computePlanetDiagnostics(grid, atmosphereConfiguration, atmosphereState);

    requireStateCondition(
        vacuumDiagnostics.totalAtmosphereMassKilograms == 0.0 &&
            zeroPressureState.outgoingLongwaveFluxWattsPerSquareMeter ==
                vacuumState.outgoingLongwaveFluxWattsPerSquareMeter &&
            std::abs(atmosphereDiagnostics.meanSurfaceAtmosphericPressurePascals - 101325.0) < 1.0e-6 &&
            std::abs(atmosphereDiagnostics.relativeAtmosphereMassDrift) < 1.0e-14 &&
            std::abs(atmosphereDiagnostics.relativeEnergyBudgetDrift) < 1.0e-14 &&
            std::abs(cellSample.atmosphereSurfacePressurePascals - 101325.0) < 1.0e-6 &&
            cellSample.atmosphereLowerLayerTemperatureKelvin > 0.0 &&
            cellSample.atmosphereUpperLayerTemperatureKelvin > 0.0 &&
            outgassedDiagnostics.totalRadiatedEnergyJoules >
                grid.cellAreasSquareMeters[0U] * atmosphericRadiatedEnergyPerSquareMeter &&
            outgassedDiagnostics.totalAbsorbedSolarEnergyJoules >
                grid.cellAreasSquareMeters[0U] * atmosphericSolarEnergyPerSquareMeter &&
            std::abs(outgassedDiagnostics.relativeAtmosphereMassDrift) < 1.0e-14 &&
            std::abs(outgassedDiagnostics.relativeEnergyBudgetDrift) < 1.0e-14,
        "#383: Atmosphere initialization, vacuum parity, cell sampling, and mixed vacuum+atmosphere+outgassing diagnostics close to 1e-14"
    );

    // Pass DAG: atmosphere-only jump activates PlanetRadiativeJumpAtmosphereRadiation and requires equilibration.
    planet::PlanetConfiguration atmosphereOnlyConfiguration = baseConfiguration;
    atmosphereOnlyConfiguration.enableRadiativeCoolingToSpace = false;
    atmosphereOnlyConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    atmosphereOnlyConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    atmosphereOnlyConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
    planet::applyPlanetPhysicsToggles(
        atmosphereOnlyConfiguration, planet::PlanetPhysicsToggles{false, false, false, false, true}
    );
    const pipeline::CompiledProductionSimulationPlan atmosphereOnlyPlan =
        pipeline::compileProductionSimulationPlan(atmosphereOnlyConfiguration);
    requireStateCondition(
        atmosphereOnlyPlan.isValid &&
            atmosphereOnlyPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
                pipeline::SimulationPassIdentifier::PlanetAtmosphereRadiation
            ) &&
            atmosphereOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
                pipeline::SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereRadiation
            ) &&
            atmosphereOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
                pipeline::SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration
            ),
        "#383: Pass DAG activates atmosphere radiation & mandatory equilibration for atmosphere-only live steps and jumps"
    );
}

} // namespace

int runPlanetaryAtmosphereStateContractTests() {
    stateFailureCount = 0;
    testPlanetInitializationDiagnosticsOutgassingAndPassDag();
    return stateFailureCount;
}

} // namespace derivean::simulation::test
