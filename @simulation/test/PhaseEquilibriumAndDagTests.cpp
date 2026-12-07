// Cohesive unit & contract tests for Pass DAG validation, production plan toggle derivation, missing-equilibration rejection, and Slice 2 phase equilibrium invariants (531 lines).
#include "PhaseEquilibriumAndDagTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "pipeline/fn/CompileSimulationGraph.hpp"
#include "planet/type/PlanetConfiguration.hpp"

#include <array>
#include <cmath>
#include <cstdio>
#include <string_view>
#include <vector>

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

// Removes a pass from a production pass specification list and rewires any downstream dependencies
// that pointed at it to its own predecessors so the validator tests thermodynamic equilibration
// closure rather than missing-dependency syntax errors.
std::vector<pipeline::SimulationPassSpecification> removePassAndRewireDependencies(
    std::span<const pipeline::SimulationPassSpecification> sourceSpecifications,
    std::string_view removedIdentifier
) {
    std::array<std::string_view, 4> replacementDependencies{};
    for (const auto& specification : sourceSpecifications) {
        if (specification.identifier == removedIdentifier) {
            replacementDependencies = specification.afterPassIdentifiers;
            break;
        }
    }

    std::vector<pipeline::SimulationPassSpecification> mutatedSpecifications;
    mutatedSpecifications.reserve(sourceSpecifications.size());
    for (const auto& specification : sourceSpecifications) {
        if (specification.identifier == removedIdentifier) {
            continue;
        }
        pipeline::SimulationPassSpecification updatedSpecification = specification;
        std::array<std::string_view, 4> rewiredDependencies{};
        std::size_t writeIndex = 0U;
        for (const std::string_view dependencyIdentifier : specification.afterPassIdentifiers) {
            if (dependencyIdentifier.empty()) {
                continue;
            }
            if (dependencyIdentifier == removedIdentifier) {
                for (const std::string_view predecessorIdentifier : replacementDependencies) {
                    if (!predecessorIdentifier.empty() && writeIndex < rewiredDependencies.size()) {
                        rewiredDependencies[writeIndex++] = predecessorIdentifier;
                    }
                }
            } else if (writeIndex < rewiredDependencies.size()) {
                rewiredDependencies[writeIndex++] = dependencyIdentifier;
            }
        }
        updatedSpecification.afterPassIdentifiers = rewiredDependencies;
        mutatedSpecifications.push_back(updatedSpecification);
    }
    return mutatedSpecifications;
}

bool errorMentionsEquilibration(const std::string& errorMessage) {
    return errorMessage.find("equilibration") != std::string::npos ||
           errorMessage.find("Equilibration") != std::string::npos;
}

void testSimulationPassDagValidation() {
    using namespace derivean::simulation::pipeline;

    const CompiledSimulationGraph planetGraph = buildCanonicalPlanetStepGraph();
    const CompiledSimulationGraph jumpGraph = buildCanonicalRadiativeJumpGraph();
    const CompiledSimulationGraph surfaceGraph = buildCanonicalSurfaceStepGraph();
    requireTest(
        planetGraph.isValid && jumpGraph.isValid && surfaceGraph.isValid &&
            planetGraph.orderedPasses.size() == productionPlanetStepPassSpecifications().size() &&
            jumpGraph.orderedPasses.size() == productionPlanetRadiativeJumpPassSpecifications().size() &&
            surfaceGraph.orderedPasses.size() == productionSurfaceStepPassSpecifications().size(),
        "Pass DAG: canonical production planet, radiative-jump, and surface step graphs compile cleanly"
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
        {
            "pass_alpha",
            SimulationPassKind::Process,
            SimulationFieldMask::FluidDepth,
            SimulationFieldMask::FluidDepth,
            {"pass_beta"},
            SimulationFieldMask::None,
            SimulationFieldMask::None,
        },
        {
            "pass_beta",
            SimulationPassKind::Process,
            SimulationFieldMask::FluidDepth,
            SimulationFieldMask::FluidDepth,
            {"pass_alpha"},
            SimulationFieldMask::None,
            SimulationFieldMask::None,
        },
    }};
    requireTest(
        !compileSimulationGraph(cyclicPasses).isValid,
        "Pass DAG: Kahn topological sort rejects cyclic pass graphs"
    );

    const std::array<SimulationPassSpecification, 2> missingEquilibration = {{
        {
            "cool_only",
            SimulationPassKind::Process,
            SimulationFieldMask::TotalEnthalpy,
            SimulationFieldMask::TotalEnthalpy,
            {},
            SimulationFieldMask::TotalEnthalpy,
            SimulationFieldMask::None,
        },
        {
            "read_temperature",
            SimulationPassKind::Process,
            SimulationFieldMask::Temperature,
            SimulationFieldMask::Momentum,
            {"cool_only"},
            SimulationFieldMask::None,
            SimulationFieldMask::None,
        },
    }};
    requireTest(
        !compileSimulationGraph(missingEquilibration).isValid,
        "Pass DAG: rejects graphs that read Temperature/Phase after dirtying TotalEnthalpy without Equilibration"
    );

    // Writing TotalEnthalpy in any non-Equilibration pass must dirty equilibration automatically even if
    // dirtiesEquilibrationFields was left SimulationFieldMask::None.
    const std::array<SimulationPassSpecification, 1> implicitEnthalpyWrite = {{
        {
            "implicit_enthalpy_writer",
            SimulationPassKind::Process,
            SimulationFieldMask::FluidDepth,
            SimulationFieldMask::TotalEnthalpy,
            {},
            SimulationFieldMask::None,
            SimulationFieldMask::None,
        },
    }};
    const CompiledSimulationGraph implicitDirtyResult = compileSimulationGraph(implicitEnthalpyWrite);
    requireTest(
        !implicitDirtyResult.isValid && errorMentionsEquilibration(implicitDirtyResult.errorMessage),
        "Pass DAG: writing TotalEnthalpy without explicit dirtiesEquilibrationFields still requires Equilibration"
    );
}

void testProductionPlanToggleDerivationAndMissingEquilibrationRejection() {
    using namespace derivean::simulation;
    using namespace derivean::simulation::pipeline;

    planet::PlanetConfiguration allEnabledConfiguration{};
    planet::PlanetConfiguration radiativeDisabledConfiguration{};
    radiativeDisabledConfiguration.enableRadiativeCoolingToSpace = false;
    planet::PlanetConfiguration solarOnlyConfiguration{};
    solarOnlyConfiguration.enableRadiativeCoolingToSpace = false;
    solarOnlyConfiguration.astronomyConfiguration.enableSolarInsolation = true;
    solarOnlyConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
    planet::applyPlanetPhysicsToggles(
        solarOnlyConfiguration, planet::PlanetPhysicsToggles{false, false, false, false}
    );
    planet::PlanetConfiguration solarDisabledConfiguration{};
    solarDisabledConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    planet::PlanetConfiguration geothermalDisabledConfiguration{};
    geothermalDisabledConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    planet::PlanetConfiguration experimentAConfiguration{};
    planet::applyPlanetPhysicsToggles(
        experimentAConfiguration, planet::PlanetPhysicsToggles{true, false, false, false}
    );
    planet::PlanetConfiguration radiogenicOnlyConfiguration{};
    radiogenicOnlyConfiguration.enableRadiativeCoolingToSpace = false;
    radiogenicOnlyConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    radiogenicOnlyConfiguration.interiorConfiguration.enableRadiogenicDecay = true;
    planet::applyPlanetPhysicsToggles(
        radiogenicOnlyConfiguration, planet::PlanetPhysicsToggles{false, false, false, false}
    );
    planet::PlanetConfiguration allThermalDisabledConfiguration{};
    allThermalDisabledConfiguration.enableRadiativeCoolingToSpace = false;
    allThermalDisabledConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    allThermalDisabledConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    allThermalDisabledConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
    planet::applyPlanetPhysicsToggles(
        allThermalDisabledConfiguration, planet::PlanetPhysicsToggles{false, false, false, false}
    );

    const CompiledProductionSimulationPlan allEnabledPlan =
        compileProductionSimulationPlan(allEnabledConfiguration);
    const CompiledProductionSimulationPlan radiativeDisabledPlan =
        compileProductionSimulationPlan(radiativeDisabledConfiguration);
    const CompiledProductionSimulationPlan solarOnlyPlan =
        compileProductionSimulationPlan(solarOnlyConfiguration);
    const CompiledProductionSimulationPlan solarDisabledPlan =
        compileProductionSimulationPlan(solarDisabledConfiguration);
    const CompiledProductionSimulationPlan geothermalDisabledPlan =
        compileProductionSimulationPlan(geothermalDisabledConfiguration);
    const CompiledProductionSimulationPlan experimentAPlan =
        compileProductionSimulationPlan(experimentAConfiguration);
    const CompiledProductionSimulationPlan radiogenicOnlyPlan =
        compileProductionSimulationPlan(radiogenicOnlyConfiguration);
    const CompiledProductionSimulationPlan allThermalDisabledPlan =
        compileProductionSimulationPlan(allThermalDisabledConfiguration);

    const bool toggleActivationMatches =
        allEnabledPlan.isValid &&
        radiativeDisabledPlan.isValid &&
        solarOnlyPlan.isValid &&
        solarDisabledPlan.isValid &&
        geothermalDisabledPlan.isValid &&
        experimentAPlan.isValid &&
        radiogenicOnlyPlan.isValid &&
        allThermalDisabledPlan.isValid &&
        allEnabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeCooling
        ) &&
        allEnabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetThermodynamicEquilibration
        ) &&
        !radiativeDisabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeCooling
        ) &&
        // #143: Solar heating remains active independently when longwave radiative cooling is disabled.
        radiativeDisabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetSolarInsolation
        ) &&
        solarOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetSolarInsolationJump
        ) &&
        solarOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration
        ) &&
        solarOnlyPlan.surfaceRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceSolarInsolation
        ) &&
        solarOnlyPlan.surfaceRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration
        ) &&
        radiativeDisabledPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetInteriorGeothermalJump
        ) &&
        radiativeDisabledPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration
        ) &&
        !solarDisabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetSolarInsolation
        ) &&
        solarDisabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeCooling
        ) &&
        !geothermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceAnchorInteriorStep
        ) &&
        !geothermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceAnchorInteriorEquilibration
        ) &&
        geothermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration
        ) &&
        !experimentAPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetMantleLateralDiffusion
        ) &&
        !experimentAPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetCrustalDifferentiationAndIsostasy
        ) &&
        // #166: Independent radiogenic heating activates PlanetRadiativeJumpRadiogenicHeating without dirtying TotalEnthalpy.
        radiogenicOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeJumpRadiogenicHeating
        ) &&
        !radiogenicOnlyPlan.planetRadiativeJumpGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetRadiativeJumpThermodynamicEquilibration
        ) &&
        radiogenicOnlyPlan.surfaceRadiativeJumpGraph.activeDispatchPassIdentifierMask == 0ULL &&
        allThermalDisabledPlan.planetStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::PlanetThermodynamicEquilibration
        ) &&
        allThermalDisabledPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask == 0ULL &&
        allThermalDisabledPlan.surfaceRadiativeJumpGraph.activeDispatchPassIdentifierMask == 0ULL &&
        !allThermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceRadiativeThermodynamicEquilibration
        ) &&
        allThermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceThermodynamicEquilibration
        ) &&
        allThermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceCouplingThermodynamicEquilibration
        ) &&
        allThermalDisabledPlan.surfaceStepGraph.isPassIdentifierActiveForDispatch(
            SimulationPassIdentifier::SurfaceRefluxThermodynamicEquilibration
        );
    requireTest(
        toggleActivationMatches,
        "Production Pass Plan (#136): active dispatch passes derive accurately across all toggle combinations"
    );

    const auto basePlanetPasses = productionPlanetStepPassSpecifications();
    const auto basePlanetJumpPasses = productionPlanetRadiativeJumpPassSpecifications();
    const auto baseSurfacePasses = productionSurfaceStepPassSpecifications();
    const auto baseSurfaceJumpPasses = productionSurfaceRadiativeJumpPassSpecifications();

    // Mutate the ACTUAL production PlanetStep plan to drop PlanetThermodynamicEquilibration:
    // must be rejected across ALL toggle states, including when cooling, solar, and geothermal are all OFF
    // (continuum advection still writes TotalEnthalpy!).
    const auto planetWithoutEquilibration =
        removePassAndRewireDependencies(basePlanetPasses, "planet_thermodynamic_equilibration");
    const std::array<planet::PlanetConfiguration, 6> planetConfigurations = {
        allEnabledConfiguration,
        radiativeDisabledConfiguration,
        solarDisabledConfiguration,
        geothermalDisabledConfiguration,
        experimentAConfiguration,
        allThermalDisabledConfiguration,
    };
    bool planetMissingEquilibrationRejectedAll = true;
    for (const auto& configuration : planetConfigurations) {
        const CompiledProductionSimulationPlan mutatedPlan = compileProductionSimulationPlanFromSpecifications(
            extractSimulationPlanToggleState(configuration),
            planetWithoutEquilibration,
            basePlanetJumpPasses,
            baseSurfacePasses,
            baseSurfaceJumpPasses
        );
        if (mutatedPlan.isValid || !errorMentionsEquilibration(mutatedPlan.errorMessage)) {
            planetMissingEquilibrationRejectedAll = false;
        }
    }
    requireTest(
        planetMissingEquilibrationRejectedAll,
        "Production Pass Plan (#136): dropping PlanetStep equilibration is rejected even with all thermal processes disabled"
    );

    // Mutate the ACTUAL production PlanetRadiativeJump plan to drop thermodynamic_phase_equilibration:
    // must be rejected whenever radiative cooling OR geothermal is enabled (including when the other is disabled!).
    const auto planetJumpWithoutEquilibration =
        removePassAndRewireDependencies(basePlanetJumpPasses, "thermodynamic_phase_equilibration");
    const std::array<planet::PlanetConfiguration, 5> activeJumpConfigurations = {
        allEnabledConfiguration,
        radiativeDisabledConfiguration,
        solarOnlyConfiguration,
        solarDisabledConfiguration,
        geothermalDisabledConfiguration,
    };
    bool planetJumpMissingEquilibrationRejected = true;
    for (const auto& configuration : activeJumpConfigurations) {
        const CompiledProductionSimulationPlan mutatedPlan = compileProductionSimulationPlanFromSpecifications(
            extractSimulationPlanToggleState(configuration),
            basePlanetPasses,
            planetJumpWithoutEquilibration,
            baseSurfacePasses,
            baseSurfaceJumpPasses
        );
        if (mutatedPlan.isValid || !errorMentionsEquilibration(mutatedPlan.errorMessage)) {
            planetJumpMissingEquilibrationRejected = false;
        }
    }
    requireTest(
        planetJumpMissingEquilibrationRejected,
        "Production Pass Plan (#136): dropping RadiativeJump equilibration is rejected when cooling or geothermal is disabled"
    );

    // Mutate the ACTUAL production SurfaceStep plan to drop each mandatory equilibration pass:
    // - continuum/coupling/reflux equilibrations must fail even when ALL thermal processes are OFF;
    // - surface radiative equilibration must fail whenever cooling OR geothermal is ON;
    // - anchor interior equilibration must fail whenever geothermal is ON (even when cooling/solar are OFF).
    const std::array<std::string_view, 3> alwaysDirtySurfaceEquilibrations = {
        "surface_thermodynamic_equilibration",
        "surface_coupling_thermodynamic_equilibration",
        "surface_reflux_thermodynamic_equilibration",
    };
    bool surfaceAlwaysDirtyEquilibrationRejected = true;
    for (const std::string_view equilibrationIdentifier : alwaysDirtySurfaceEquilibrations) {
        const auto mutatedSurfacePasses =
            removePassAndRewireDependencies(baseSurfacePasses, equilibrationIdentifier);
        for (const auto& configuration : planetConfigurations) {
            const CompiledProductionSimulationPlan mutatedPlan = compileProductionSimulationPlanFromSpecifications(
                extractSimulationPlanToggleState(configuration),
                basePlanetPasses,
                basePlanetJumpPasses,
                mutatedSurfacePasses,
                baseSurfaceJumpPasses
            );
            if (mutatedPlan.isValid || !errorMentionsEquilibration(mutatedPlan.errorMessage)) {
                surfaceAlwaysDirtyEquilibrationRejected = false;
            }
        }
    }
    const auto surfaceWithoutRadiativeEquilibration =
        removePassAndRewireDependencies(baseSurfacePasses, "surface_radiative_thermodynamic_equilibration");
    const auto surfaceJumpWithoutRadiativeEquilibration =
        removePassAndRewireDependencies(baseSurfaceJumpPasses, "surface_radiative_thermodynamic_equilibration");
    bool surfaceThermalEquilibrationRejected = true;
    for (const auto& configuration : activeJumpConfigurations) {
        const SimulationPlanToggleState toggleState = extractSimulationPlanToggleState(configuration);
        const CompiledProductionSimulationPlan mutatedStepPlan = compileProductionSimulationPlanFromSpecifications(
            toggleState,
            basePlanetPasses,
            basePlanetJumpPasses,
            surfaceWithoutRadiativeEquilibration,
            baseSurfaceJumpPasses
        );
        const CompiledProductionSimulationPlan mutatedJumpPlan = compileProductionSimulationPlanFromSpecifications(
            toggleState,
            basePlanetPasses,
            basePlanetJumpPasses,
            baseSurfacePasses,
            surfaceJumpWithoutRadiativeEquilibration
        );
        if (mutatedStepPlan.isValid || !errorMentionsEquilibration(mutatedStepPlan.errorMessage) ||
            mutatedJumpPlan.isValid || !errorMentionsEquilibration(mutatedJumpPlan.errorMessage)) {
            surfaceThermalEquilibrationRejected = false;
        }
    }
    const auto surfaceWithoutAnchorEquilibration =
        removePassAndRewireDependencies(baseSurfacePasses, "surface_anchor_interior_equilibration");
    const CompiledProductionSimulationPlan missingAnchorEquilibrationCoolingOff =
        compileProductionSimulationPlanFromSpecifications(
            extractSimulationPlanToggleState(radiativeDisabledConfiguration),
            basePlanetPasses,
            basePlanetJumpPasses,
            surfaceWithoutAnchorEquilibration,
            baseSurfaceJumpPasses
        );
    requireTest(
        surfaceAlwaysDirtyEquilibrationRejected &&
            surfaceThermalEquilibrationRejected &&
            !missingAnchorEquilibrationCoolingOff.isValid &&
            errorMentionsEquilibration(missingAnchorEquilibrationCoolingOff.errorMessage),
        "Production Pass Plan (#136): dropping any SurfaceStep or SurfaceRadiativeJump equilibration is rejected across disabled processes"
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
    const auto equilibrium2250 = material::equilibratePhaseFromEnthalpy(theta2250, moltenPeridotite);
    const auto equilibrium1700 = material::equilibratePhaseFromEnthalpy(theta1700, moltenPeridotite);
    const auto equilibrium1200 = material::equilibratePhaseFromEnthalpy(theta1200, moltenPeridotite);

    requireTest(
        std::abs(equilibrium2250.temperatureKelvin - 2250.0) < 1.0e-9 && equilibrium2250.solidFraction == 0.0 &&
            equilibrium2250.effectiveMaterialIdentifier == moltenPeridotite && !equilibrium2250.isRheologicallyLocked &&
            std::abs(equilibrium1700.temperatureKelvin - 1700.0) < 1.0e-9 &&
            std::abs(equilibrium1700.solidFraction - 0.5) < 1.0e-9 && !equilibrium1700.isRheologicallyLocked &&
            std::abs(equilibrium1200.temperatureKelvin - 1200.0) < 1.0e-9 && equilibrium1200.solidFraction == 1.0 &&
            equilibrium1200.effectiveMaterialIdentifier == material::MaterialIdentifier::Peridotite &&
            equilibrium1200.isRheologicallyLocked,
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
    testProductionPlanToggleDerivationAndMissingEquilibrationRejection();
    testSlice2PhaseEquilibriumInvariants();
    return localFailureCount;
}

} // namespace derivean::simulation::test
