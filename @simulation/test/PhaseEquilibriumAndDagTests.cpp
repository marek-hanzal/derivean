#include "PhaseEquilibriumAndDagTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"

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

    const std::array<SimulationPassSpecification, 2> cyclicPasses = {{
        {"pass_alpha", K::Process, F::FluidDepth, F::FluidDepth, {"pass_beta"}, F::None, F::None},
        {"pass_beta", K::Process, F::FluidDepth, F::FluidDepth, {"pass_alpha"}, F::None, F::None},
    }};
    requireTest(
        !compileSimulationGraph(cyclicPasses).isValid,
        "Pass DAG: Kahn topological sort rejects cyclic pass graphs"
    );

    const std::array<SimulationPassSpecification, 2> missingEquilibration = {{
        {"cool_only", K::Process, F::TotalEnthalpy, F::TotalEnthalpy, {}, F::TotalEnthalpy, F::None},
        {"read_temp", K::Process, F::Temperature, F::Momentum, {"cool_only"}, F::None, F::None},
    }};
    requireTest(
        !compileSimulationGraph(missingEquilibration).isValid,
        "Pass DAG: rejects graphs that read Temperature/Phase after dirtying TotalEnthalpy without Equilibration"
    );
}

void testSlice2PhaseEquilibriumInvariants() {
    using namespace derivean::simulation;
    const material::MaterialIdentifier moltenPeridotite =
        material::makeMoltenMaterial(material::MaterialIdentifier::Peridotite);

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
}

} // namespace

int runPhaseEquilibriumAndPassDagTests() {
    localFailureCount = 0;
    testSimulationPassDagValidation();
    testSlice2PhaseEquilibriumInvariants();
    return localFailureCount;
}

} // namespace derivean::simulation::test
