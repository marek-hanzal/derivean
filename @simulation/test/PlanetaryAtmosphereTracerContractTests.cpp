#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "pipeline/validation/fn/ValidateProductionDispatchBindings.hpp"
#include "planet/atmosphere/fn/AtmosphereTracerContract.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "planet/type/PlanetPhysicsToggles.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>
#include <cstdint>

namespace derivean::simulation::test {

namespace {

int tracerFailureCount = 0;

void requireTracerCondition(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "[FAIL] %s\n", description);
        ++tracerFailureCount;
    } else {
        std::printf("[PASS] %s\n", description);
    }
}

double computeHighOrderReferenceTimeAveragedTransmittance(
    const planet::PlanetAtmosphereConfiguration& configuration,
    double lowerInitialMass,
    double upperInitialMass,
    double intervalDurationSeconds
) noexcept {
    constexpr std::uint32_t sampleCount = 16384U;
    const double lowerExtinction = configuration.lowerLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram;
    const double upperExtinction = configuration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram;
    const double lowerTimescale = configuration.lowerLayerTracerSedimentationTimescaleSeconds;
    const double upperTimescale = configuration.upperLayerTracerRemovalTimescaleSeconds;
    const double lowerDecayRatio = (lowerTimescale > 0.0) ? (intervalDurationSeconds / lowerTimescale) : 0.0;
    const double upperDecayRatio = (upperTimescale > 0.0) ? (intervalDurationSeconds / upperTimescale) : 0.0;
    const double step = 1.0 / static_cast<double>(sampleCount);
    double sum = 0.0;
    for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const double normalizedTime = (static_cast<double>(sampleIndex) + 0.5) * step;
        const double lowerOpticalDepth =
            lowerExtinction * lowerInitialMass * ((lowerDecayRatio > 0.0) ? std::exp(-lowerDecayRatio * normalizedTime) : 1.0);
        const double upperOpticalDepth =
            upperExtinction * upperInitialMass * ((upperDecayRatio > 0.0) ? std::exp(-upperDecayRatio * normalizedTime) : 1.0);
        sum += planet::computeBeerLambertSolarTransmittance(
            lowerOpticalDepth + upperOpticalDepth, configuration.maximumTracerOpticalDepth
        );
    }
    return sum * step;
}

void testBeerLambertTransmittanceAndTimeAveraging() {
    planet::PlanetAtmosphereConfiguration configuration{};
    const double zeroOpticalDepth = planet::computeAtmosphereTracerOpticalDepth(configuration, 0.0, 0.0);
    const double zeroTransmittance = planet::computeBeerLambertSolarTransmittance(
        zeroOpticalDepth, configuration.maximumTracerOpticalDepth
    );
    const double zeroIntervalTransmittance = planet::computeTimeAveragedBeerLambertSolarTransmittance(
        configuration, 0.0, 0.0, 31557600.0
    );

    const double aerosolMass = 2.0e-4;
    const double expectedOpticalDepth =
        configuration.upperLayerTracerShortwaveExtinctionCrossSectionSquareMetersPerKilogram * aerosolMass;
    const double actualOpticalDepth = planet::computeAtmosphereTracerOpticalDepth(configuration, 0.0, aerosolMass);
    const double instantaneousTransmittance = planet::computeBeerLambertSolarTransmittance(
        actualOpticalDepth, configuration.maximumTracerOpticalDepth
    );

    planet::PlanetAtmosphereConfiguration staticConfiguration = configuration;
    staticConfiguration.lowerLayerTracerSedimentationTimescaleSeconds = 0.0;
    staticConfiguration.upperLayerTracerRemovalTimescaleSeconds = 0.0;
    const double steadyTransmittance = planet::computeTimeAveragedBeerLambertSolarTransmittance(
        staticConfiguration, 0.0, aerosolMass, 86400.0
    );

    // Verify paneled 8-point Gauss-Legendre accuracy across short (1 day), medium (1 year), and deep (100 year) jumps,
    // including simultaneous fast lower tephra sedimentation + slow upper aerosol removal at high optical depth.
    const double oneDayError = std::abs(
        planet::computeTimeAveragedBeerLambertSolarTransmittance(configuration, 0.04, 0.0005, 86400.0) -
        computeHighOrderReferenceTimeAveragedTransmittance(configuration, 0.04, 0.0005, 86400.0)
    );
    const double oneYearError = std::abs(
        planet::computeTimeAveragedBeerLambertSolarTransmittance(configuration, 0.2, 0.002, 31557600.0) -
        computeHighOrderReferenceTimeAveragedTransmittance(configuration, 0.2, 0.002, 31557600.0)
    );
    const double hundredYearError = std::abs(
        planet::computeTimeAveragedBeerLambertSolarTransmittance(configuration, 0.5, 0.01, 100.0 * 31557600.0) -
        computeHighOrderReferenceTimeAveragedTransmittance(configuration, 0.5, 0.01, 100.0 * 31557600.0)
    );

    requireTracerCondition(
        zeroOpticalDepth == 0.0 && zeroTransmittance == 1.0 && zeroIntervalTransmittance == 1.0 &&
            std::abs(actualOpticalDepth - expectedOpticalDepth) < 1.0e-15 &&
            std::abs(instantaneousTransmittance - std::exp(-expectedOpticalDepth)) < 1.0e-15 &&
            std::abs(steadyTransmittance - std::exp(-expectedOpticalDepth)) < 1.0e-15 &&
            oneDayError < 1.0e-6 && oneYearError < 1.0e-6 && hundredYearError < 1.0e-5,
        "#385: Beer-Lambert transmittance preserves exact 1.0 vacuum identity and <1e-5 paneled Gauss-Legendre accuracy from 1 day to 100 years"
    );
}

void testUniformMixingRatioSeederAndTracerBudgetClosure() {
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.lloydRelaxationIterations = 8U;
    configuration.enableRadiativeCoolingToSpace = false;
    configuration.physicsToggles.enablePlanetaryAtmosphere = true;

    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers,
        configuration.planetRadiusMeters,
        configuration.lloydRelaxationIterations
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);
    const planet::PlanetDiagnostics zeroTracerDiagnostics = planet::computePlanetDiagnostics(grid, configuration, state);
    // Make cell 0 airless to verify zero airborne injection/seeding on airless cells.
    state.atmosphereLowerLayerMassKilogramsPerSquareMeter[0U] = 0.0;
    state.atmosphereUpperLayerMassKilogramsPerSquareMeter[0U] = 0.0;

    constexpr double lowerMixingRatio = 1.0e-4;
    constexpr double upperMixingRatio = 2.0e-5;
    constexpr double specificEnthalpy = 5.0e5;
    planet::initializeUniformAtmosphereTracerMixingRatio(
        grid, configuration, lowerMixingRatio, upperMixingRatio, specificEnthalpy, state
    );

    const planet::PlanetDiagnostics initialDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    // Simulate conservative source injection + sedimentation + upper removal across cells 1 and 2, verifying exact closure.
    const double injectedLowerMass = 0.25;
    const double injectedLowerEnthalpy = injectedLowerMass * specificEnthalpy;
    state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[1U] += injectedLowerMass;
    state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[1U] += injectedLowerEnthalpy;
    state.atmosphereCumulativeLowerLayerTracerSourceMassKilogramsPerSquareMeter[1U] += injectedLowerMass;
    state.atmosphereCumulativeLowerLayerTracerSourceEnthalpyJoulesPerSquareMeter[1U] += injectedLowerEnthalpy;

    const double settledMass = 0.5 * state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[1U];
    const double settledEnthalpy = 0.5 * state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[1U];
    state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[1U] -= settledMass;
    state.atmosphereLowerLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[1U] -= settledEnthalpy;
    state.atmosphereLowerLayerDepositedTracerMassKilogramsPerSquareMeter[1U] += settledMass;
    state.atmosphereLowerLayerDepositedTracerEnthalpyJoulesPerSquareMeter[1U] += settledEnthalpy;

    const double removedMass = 0.25 * state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[2U];
    const double removedEnthalpy = 0.25 * state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[2U];
    state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[2U] -= removedMass;
    state.atmosphereUpperLayerSuspendedTracerEnthalpyJoulesPerSquareMeter[2U] -= removedEnthalpy;
    state.atmosphereUpperLayerRemovedTracerMassKilogramsPerSquareMeter[2U] += removedMass;
    state.atmosphereUpperLayerRemovedTracerEnthalpyJoulesPerSquareMeter[2U] += removedEnthalpy;

    const planet::PlanetDiagnostics evolvedDiagnostics =
        planet::computePlanetDiagnostics(grid, configuration, state);

    const double expectedAirlessMass =
        state.atmosphereLowerLayerSuspendedTracerMassKilogramsPerSquareMeter[0U] +
        state.atmosphereUpperLayerSuspendedTracerMassKilogramsPerSquareMeter[0U];
    requireTracerCondition(
        expectedAirlessMass == 0.0 && !zeroTracerDiagnostics.hasActiveAirborneOrPendingAtmosphereTracer &&
            initialDiagnostics.hasActiveAirborneOrPendingAtmosphereTracer &&
            initialDiagnostics.totalLowerAtmosphereSuspendedTracerMassKilograms > 0.0 &&
            initialDiagnostics.totalUpperAtmosphereSuspendedTracerMassKilograms > 0.0 &&
            initialDiagnostics.maximumAtmosphereTracerOpticalDepth > 0.0 &&
            std::abs(initialDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-14 &&
            std::abs(initialDiagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-14 &&
            evolvedDiagnostics.totalLowerAtmosphereDepositedTracerMassKilograms > 0.0 &&
            evolvedDiagnostics.totalUpperAtmosphereRemovedTracerMassKilograms > 0.0 &&
            evolvedDiagnostics.totalAtmosphereTracerSourceMassKilograms > 0.0 &&
            std::abs(evolvedDiagnostics.relativeAtmosphereTracerMassDrift) < 1.0e-14 &&
            std::abs(evolvedDiagnostics.relativeAtmosphereTracerEnthalpyDrift) < 1.0e-14,
        "#385: Uniform tracer mixing-ratio seeder guards airless cells and closes 48-bit mass/enthalpy budgets (<1e-14)"
    );
}

void testExhaustivePhysicsTogglesPassGraphMatrix() {
    using namespace derivean::simulation::pipeline;
    bool allCombinationsValid = true;
    std::uint32_t testedCombinationCount = 0U;

    // Exhaustively test all 2^5 = 32 PlanetPhysicsToggles combinations x 4 atmosphere dynamics/tracer modes
    // x 4 cooling/insolation modes = 512 production simulation plans against the Pass DAG and 64-bit mask limit.
    for (std::uint32_t toggleMask = 0U; toggleMask < 32U; ++toggleMask) {
        const planet::PlanetPhysicsToggles physicsToggles{
            (toggleMask & 1U) != 0U, (toggleMask & 2U) != 0U, (toggleMask & 4U) != 0U,
            (toggleMask & 8U) != 0U, (toggleMask & 16U) != 0U,
        };
        for (std::uint32_t atmosphereMode = 0U; atmosphereMode < 4U; ++atmosphereMode) {
            for (std::uint32_t radiationMode = 0U; radiationMode < 4U; ++radiationMode) {
                planet::PlanetConfiguration configuration{};
                planet::applyPlanetPhysicsToggles(configuration, physicsToggles);
                configuration.atmosphereConfiguration.enableAtmosphericDynamics = (atmosphereMode & 1U) != 0U;
                configuration.atmosphereConfiguration.enableAtmosphericTracerTransport = (atmosphereMode & 2U) != 0U;
                configuration.enableRadiativeCoolingToSpace = (radiationMode & 1U) != 0U;
                configuration.astronomyConfiguration.enableSolarInsolation = (radiationMode & 2U) != 0U;

                const CompiledProductionSimulationPlan plan = compileProductionSimulationPlan(configuration);
                const std::string dispatchError = findProductionSimulationPlanDispatchBindingError(plan);
                const bool atmosphereActive = physicsToggles.enablePlanetaryAtmosphere;
                const bool dynamicsActive = atmosphereActive && configuration.atmosphereConfiguration.enableAtmosphericDynamics;
                const bool tracerActive = atmosphereActive && configuration.atmosphereConfiguration.enableAtmosphericTracerTransport;
                const bool horizontalTracerActive = dynamicsActive && tracerActive;

                const auto& stepGraph = plan.planetStepGraph;
                const auto& jumpGraph = plan.planetRadiativeJumpGraph;
                const bool stepOrderingValid =
                    stepGraph.findPassIndex("planet_atmosphere_edge_flux") < stepGraph.findPassIndex("planet_atmosphere_tracer_edge_flux") &&
                    stepGraph.findPassIndex("planet_atmosphere_tracer_edge_flux") < stepGraph.findPassIndex("planet_atmosphere_tracer_limiter") &&
                    stepGraph.findPassIndex("planet_atmosphere_tracer_limiter") < stepGraph.findPassIndex("planet_atmosphere_tracer_cell_update") &&
                    stepGraph.findPassIndex("planet_atmosphere_tracer_cell_update") < stepGraph.findPassIndex("planet_atmosphere_cell_update");

                const bool activeFlagsMatch =
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereRadiation) == atmosphereActive &&
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereEdgeFlux) == dynamicsActive &&
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereCellUpdate) == dynamicsActive &&
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereTracerEdgeFlux) == horizontalTracerActive &&
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereTracerLimiter) == horizontalTracerActive &&
                    stepGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetAtmosphereTracerCellUpdate) == tracerActive &&
                    jumpGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereRadiation) == atmosphereActive &&
                    jumpGraph.isPassIdentifierActiveForDispatch(SimulationPassIdentifier::PlanetRadiativeJumpAtmosphereTracer) == tracerActive;

                if (!plan.isValid || !dispatchError.empty() || !stepOrderingValid || !activeFlagsMatch) {
                    allCombinationsValid = false;
                }
                ++testedCombinationCount;
            }
        }
    }

    requireTracerCondition(
        allCombinationsValid && testedCombinationCount == 512U,
        "#385: All 512 PlanetPhysicsToggles x atmosphere/dynamics/tracer/radiation Pass DAG plans compile and bind cleanly within 64-bit mask"
    );
}

} // namespace

int runPlanetaryAtmosphereTracerContractTests() {
    tracerFailureCount = 0;
    testBeerLambertTransmittanceAndTimeAveraging();
    testUniformMixingRatioSeederAndTracerBudgetClosure();
    testExhaustivePhysicsTogglesPassGraphMatrix();
    return tracerFailureCount;
}

} // namespace derivean::simulation::test
