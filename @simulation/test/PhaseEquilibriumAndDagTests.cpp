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

    // 2. Water isothermal freezing plateau at 273.15 K with distinct solid Ice Ih c_p (2097 J/(kg*K),
    //    Feistel & Wagner 2006) vs liquid Water c_p (4182 J/(kg*K), Wagner & Pruss 2002) and shared L_f = 333,500 J/kg.
    const auto waterProperties = material::getMaterialProperties(material::MaterialIdentifier::Water);
    const auto iceProperties = material::getMaterialProperties(material::MaterialIdentifier::Ice);
    const double waterLiquidTheta = material::computeSpecificEnthalpyEquivalentKelvin(280.0, material::MaterialIdentifier::Water);
    const double waterLiquidHigherTheta =
        material::computeSpecificEnthalpyEquivalentKelvin(290.0, material::MaterialIdentifier::Water);
    const double waterSolidusTheta = material::computeSolidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterLiquidusTheta = material::computeLiquidusSpecificEnthalpyEquivalentKelvin(material::MaterialIdentifier::Water);
    const double waterSlushTheta = 0.5 * (waterSolidusTheta + waterLiquidusTheta);
    const double iceTheta260 = material::computeSpecificEnthalpyEquivalentKelvin(260.0, material::MaterialIdentifier::Ice);
    const double iceTheta250 = material::computeSpecificEnthalpyEquivalentKelvin(250.0, material::MaterialIdentifier::Ice);
    const auto waterLiquidEquilibrium =
        material::equilibratePhaseFromEnthalpy(waterLiquidTheta, material::MaterialIdentifier::Water);
    const auto waterSlushEquilibrium =
        material::equilibratePhaseFromEnthalpy(waterSlushTheta, material::MaterialIdentifier::Water);
    const auto iceEquilibrium =
        material::equilibratePhaseFromEnthalpy(iceTheta260, material::MaterialIdentifier::Ice);
    const double impliedWaterSpecificHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (waterLiquidHigherTheta - waterLiquidTheta) / 10.0;
    const double impliedIceSpecificHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (iceTheta260 - iceTheta250) / 10.0;
    const double impliedLatentHeat =
        waterProperties.specificHeatCapacityJoulesPerKilogramKelvin * (waterLiquidusTheta - waterSolidusTheta);
    requireTest(
        std::abs(waterLiquidEquilibrium.temperatureKelvin - 280.0) < 1.0e-9 &&
            waterLiquidEquilibrium.effectiveMaterialIdentifier == material::MaterialIdentifier::Water &&
            std::abs(waterSlushEquilibrium.temperatureKelvin - 273.15) < 1.0e-9 &&
            std::abs(waterSlushEquilibrium.solidFraction - 0.5) < 1.0e-9 &&
            std::abs(iceEquilibrium.temperatureKelvin - 260.0) < 1.0e-9 && iceEquilibrium.solidFraction == 1.0 &&
            iceEquilibrium.effectiveMaterialIdentifier == material::MaterialIdentifier::Ice &&
            iceEquilibrium.isRheologicallyLocked &&
            std::abs(impliedWaterSpecificHeat - waterProperties.specificHeatCapacityJoulesPerKilogramKelvin) < 1.0e-9 &&
            std::abs(impliedIceSpecificHeat - iceProperties.specificHeatCapacityJoulesPerKilogramKelvin) < 1.0e-9 &&
            std::abs(impliedLatentHeat - 333500.0) < 1.0e-6,
        "Slice 2 (#77, #118): H2O piecewise enthalpy preserves Ice Ih c_p=2097, liquid Water c_p=4182, and L_f=333,500 J/kg"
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
