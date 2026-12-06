#include "PhaseEquilibriumAndDagTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/fn/RadiativeTransfer.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/fn/AdvancePlanetContinuum.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <string_view>

namespace derivean::simulation::test {

namespace {

int localFailureCount = 0;

void requireTest(bool condition, const char* description) {
    if (!condition) {
        std::fprintf(stderr, "FAIL: %s\n", description);
        localFailureCount += 1;
    } else {
        std::printf("PASS: %s\n", description);
    }
}

void testSimulationPassDagValidation() {
    using namespace derivean::simulation::pipeline;
    using F = SimulationFieldMask;
    using K = SimulationPassKind;

    const CompiledSimulationGraph planetGraph = buildCanonicalPlanetStepGraph();
    const CompiledSimulationGraph jumpGraph = buildCanonicalRadiativeJumpGraph();
    const CompiledSimulationGraph surfaceGraph = buildCanonicalSurfaceStepGraph();
    requireTest(
        planetGraph.isValid && jumpGraph.isValid && surfaceGraph.isValid &&
            planetGraph.orderedPasses.size() == 6U && jumpGraph.orderedPasses.size() == 3U &&
            surfaceGraph.orderedPasses.size() == 5U,
        "Pass DAG: canonical planet, radiative-jump, and surface step graphs compile cleanly"
    );

    // Ablation: disabling an optional Process pass (radiative or interior geothermal) is valid,
    // while disabling an Equilibration pass is rejected.
    const std::array<std::string_view, 2> disableOptionalProcesses = {
        "planet_radiative_cooling",
        "planet_interior_geothermal",
    };
    const CompiledSimulationGraph ablatedGraph = buildCanonicalPlanetStepGraph(disableOptionalProcesses);
    const std::array<std::string_view, 1> disableEquilibration = {"planet_thermodynamic_equilibration"};
    const CompiledSimulationGraph invalidAblation = buildCanonicalPlanetStepGraph(disableEquilibration);
    requireTest(
        ablatedGraph.isValid && !invalidAblation.isValid,
        "Pass DAG: allows disabling Process passes for ablation and forbids disabling mandatory Equilibration"
    );

    // Cycle detection rejects circular dependencies.
    const std::array<SimulationPassSpecification, 2> cyclicPasses = {{
        {"pass_alpha", K::Process, F::FluidDepth, F::FluidDepth, {"pass_beta"}, F::None, F::None},
        {"pass_beta", K::Process, F::FluidDepth, F::FluidDepth, {"pass_alpha"}, F::None, F::None},
    }};
    requireTest(
        !compileSimulationGraph(cyclicPasses).isValid,
        "Pass DAG: Kahn topological sort rejects cyclic pass graphs"
    );

    // Missing Equilibration pass after dirtying TotalEnthalpy is rejected.
    const std::array<SimulationPassSpecification, 2> missingEquilibration = {{
        {"cool_only", K::Process, F::TotalEnthalpy, F::TotalEnthalpy, {}, F::TotalEnthalpy, F::None},
        {"read_temp", K::Process, F::Temperature, F::Momentum, {"cool_only"}, F::None, F::None},
    }};
    requireTest(
        !compileSimulationGraph(missingEquilibration).isValid,
        "Pass DAG: rejects graphs that read Temperature/Phase after dirtying TotalEnthalpy without Equilibration"
    );
}

void testSlice2PhaseEquilibriumLatentHeatAndSolidification() {
    using namespace derivean::simulation;
    const material::MaterialIdentifier moltenPeridotite =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);
    const material::MaterialProperties peridotiteProps = material::getMaterialProperties(moltenPeridotite);

    // 1. Exact invertible enthalpy <-> (T, solidFraction, phase) map for Peridotite (1400..2000 K, L_f = 400 kJ/kg).
    const double theta2250 = material::computeSpecificEnthalpyEquivalentKelvin(2250.0, moltenPeridotite);
    const double theta1700 = material::computeSpecificEnthalpyEquivalentKelvin(1700.0, moltenPeridotite);
    const double theta1200 = material::computeSpecificEnthalpyEquivalentKelvin(1200.0, moltenPeridotite);
    const auto eq2250 = material::equilibratePhaseFromEnthalpy(theta2250, moltenPeridotite);
    const auto eq1700 = material::equilibratePhaseFromEnthalpy(theta1700, moltenPeridotite);
    const auto eq1200 = material::equilibratePhaseFromEnthalpy(theta1200, moltenPeridotite);

    requireTest(
        std::abs(eq2250.temperatureKelvin - 2250.0) < 1.0e-9 && eq2250.solidFraction == 0.0 &&
            eq2250.effectiveMaterialIdentifier == moltenPeridotite && !eq2250.isRheologicallyLocked &&
            std::abs(eq1700.temperatureKelvin - 1700.0) < 1.0e-9 && std::abs(eq1700.solidFraction - 0.5) < 1.0e-9 &&
            !eq1700.isRheologicallyLocked &&
            std::abs(eq1200.temperatureKelvin - 1200.0) < 1.0e-9 && eq1200.solidFraction == 1.0 &&
            eq1200.effectiveMaterialIdentifier == material::MaterialIdentifier::Peridotite &&
            eq1200.isRheologicallyLocked,
        "Slice 2 (#77): Peridotite enthalpy map transitions cleanly across molten -> mush -> solid Peridotite lithology"
    );

    // 2. Water isothermal freezing plateau at 273.15 K (T stays pinned at 273.15 K while releasing latent heat).
    const double waterLiquidTheta = material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Water);
    const auto waterLiquidEq = material::equilibratePhaseFromEnthalpy(waterLiquidTheta, material::MaterialIdentifier::Water);
    const auto waterSlushEq = material::equilibratePhaseFromEnthalpy(273.15 + 40.0, material::MaterialIdentifier::Water);
    const auto iceEq = material::equilibratePhaseFromEnthalpy(260.0, material::MaterialIdentifier::Water);
    requireTest(
        std::abs(waterLiquidEq.temperatureKelvin - 280.0) < 1.0e-9 &&
            waterLiquidEq.effectiveMaterialIdentifier == material::MaterialIdentifier::Water &&
            std::abs(waterSlushEq.temperatureKelvin - 273.15) < 1.0e-9 &&
            waterSlushEq.solidFraction > 0.4 && waterSlushEq.solidFraction < 0.6 &&
            std::abs(iceEq.temperatureKelvin - 260.0) < 1.0e-9 && iceEq.solidFraction == 1.0 &&
            iceEq.effectiveMaterialIdentifier == material::MaterialIdentifier::Ice && iceEq.isRheologicallyLocked,
        "Slice 2 (#77): Pure Water preserves isothermal 273.15 K freezing plateau and locks into Ice below solidus"
    );

    // 3. 3-regime analytical cooling semigroup consistency across Liquid -> Mush -> Solid (365 x 1d == 1 x 365d).
    double steppedTheta = theta2250;
    for (int dayIndex = 0; dayIndex < 365; ++dayIndex) {
        steppedTheta = material::advanceEnthalpyRadiativeCooling(
            steppedTheta, peridotiteProps, 2000.0, material::cosmicMicrowaveBackgroundTemperatureKelvin, 86400.0
        );
    }
    const double jumpedTheta = material::advanceEnthalpyRadiativeCooling(
        theta2250, peridotiteProps, 2000.0, material::cosmicMicrowaveBackgroundTemperatureKelvin, 365.0 * 86400.0
    );
    requireTest(
        std::abs(steppedTheta - jumpedTheta) < 1.0e-6 && jumpedTheta < 1400.0,
        "Slice 2 (#77): 3-regime latent-heat radiative cooling is semigroup-exact across Liquid->Mush->Solid (< 1e-6 K)"
    );

    // 4. Full planetary solidification: +1y jump solidifies a non-plume magma ocean below 1400 K, locks Peridotite crust,
    //    arrests all continuum flow to 0.0 m/s, and conserves total mass & total enthalpy (sensible + latent) to < 1e-13.
    planet::PlanetConfiguration configuration{};
    configuration.targetCellSpacingKilometers = 440.0;
    configuration.enableRadiativeCoolingToSpace = true;
    configuration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    configuration.randomSeed = 77ULL;
    const sphere::VoronoiSphereGrid grid = sphere::buildVoronoiSphereGrid(
        configuration.targetCellSpacingKilometers, configuration.planetRadiusMeters, 8U
    );
    planet::PlanetState state = planet::initializePlanetState(grid, configuration);

    // First run a few live steps so non-zero wave velocities exist before solidification.
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, state, 120.0);
    }
    const planet::PlanetDiagnostics moltenDiagnostics = planet::computePlanetDiagnostics(grid, configuration, state);

    // Jump +1 year to freeze the global magma ocean completely below its 1400 K solidus.
    planet::advancePlanetRadiativeJump(grid, configuration, state, 365.25 * 86400.0);
    // Advance live continuum after solidification to prove solid crust remains immobilized & mass-conserved.
    for (int stepIndex = 0; stepIndex < 10; ++stepIndex) {
        planet::advancePlanetContinuum(grid, configuration, state, 120.0);
    }
    const planet::PlanetDiagnostics solidDiagnostics = planet::computePlanetDiagnostics(grid, configuration, state);
    const planet::PlanetCellSample sampleCell = planet::samplePlanetCellByIndex(grid, configuration, state, 0U);

    requireTest(
        moltenDiagnostics.maximumFlowSpeedMetersPerSecond > 0.01 &&
            solidDiagnostics.maximumTemperatureKelvin < 1400.0 &&
            solidDiagnostics.meanSolidFraction > 0.999999 &&
            solidDiagnostics.maximumFlowSpeedMetersPerSecond == 0.0 &&
            sampleCell.materialIdentifier == material::MaterialIdentifier::Peridotite &&
            sampleCell.solidFraction == 1.0 &&
            sampleCell.viscosityPascalSeconds >= 1.0e12 &&
            std::abs(solidDiagnostics.relativeMassDrift) < 1.0e-13 &&
            std::abs(solidDiagnostics.relativeEnergyBudgetDrift) < 1.0e-13,
        "Slice 2 (#77): +1y cooling solidifies Peridotite below 1400 K, arrests flow to 0 m/s, retains lithology, conserves mass+latent energy"
    );
}

} // namespace

int runPhaseEquilibriumAndPassDagTests() {
    localFailureCount = 0;
    testSimulationPassDagValidation();
    testSlice2PhaseEquilibriumLatentHeatAndSolidification();
    return localFailureCount;
}

} // namespace derivean::simulation::test
