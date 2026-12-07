// Cohesive production-path GPU contract test verifying live GpuSimulationEngine pass-plan parity across
// toggle combinations, runtime toggle recompilation, post-dispatch GPU phase equilibrium, and rejection of
// mutated production plans missing mandatory equilibration (#136, 382 lines).
#include "ProductionPassPlanContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "pipeline/fn/CompileProductionSimulationPlan.hpp"
#include "planet/type/PlanetConfiguration.hpp"
#include "simulation/fn/SimulationExecutionPlanDispatch.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <string_view>
#include <vector>

namespace derivean::application::test {

namespace {

std::vector<simulation::pipeline::SimulationPassSpecification> removePassAndRewire(
    std::span<const simulation::pipeline::SimulationPassSpecification> sourceSpecifications,
    std::string_view removedIdentifier
) {
    std::array<std::string_view, 4> replacementDependencies{};
    for (const auto& specification : sourceSpecifications) {
        if (specification.identifier == removedIdentifier) {
            replacementDependencies = specification.afterPassIdentifiers;
            break;
        }
    }

    std::vector<simulation::pipeline::SimulationPassSpecification> mutatedSpecifications;
    mutatedSpecifications.reserve(sourceSpecifications.size());
    for (const auto& specification : sourceSpecifications) {
        if (specification.identifier == removedIdentifier) {
            continue;
        }
        simulation::pipeline::SimulationPassSpecification updatedSpecification = specification;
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

bool verifyDownloadedStatesEquilibrated(
    const render::simulation::GpuSimulationEngine& gpuSimulationEngine,
    const char* scenarioLabel
) {
    std::vector<engine::gpu::GpuPlanetCellState> planetCells;
    std::vector<engine::gpu::GpuPlanetMantleLayerState> mantleLayers;
    if (!gpuSimulationEngine.downloadActivePlanetAndMantleStates(planetCells, mantleLayers) || planetCells.empty()) {
        std::fprintf(stderr, "[test-pass-plan] FAILED (%s): unable to download GPU planet states\n", scenarioLabel);
        return false;
    }

    const std::size_t planetStride = std::max<std::size_t>(1U, planetCells.size() / 64U);
    for (std::size_t cellIndex = 0U; cellIndex < planetCells.size(); cellIndex += planetStride) {
        const auto& cell = planetCells[cellIndex];
        const double depthMeters = std::max(static_cast<double>(cell.fluidDepthMeters), 1.0e-3);
        const double specificEnthalpy =
            (static_cast<double>(cell.depthTemperatureProduct) +
             static_cast<double>(cell.depthTemperatureProductLow)) /
            depthMeters;
        const std::uint32_t materialSlot =
            (cell.thermodynamicMaterialIndex >= 0.0f)
                ? static_cast<std::uint32_t>(std::lround(static_cast<double>(cell.thermodynamicMaterialIndex)))
                : static_cast<std::uint32_t>(std::lround(static_cast<double>(cell.gpuMaterialIndex)));
        const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(
            simulation::material::decodeGpuMaterialTableIndex(materialSlot)
        );
        const auto equilibrium = simulation::material::equilibratePhaseFromEnthalpy(
            specificEnthalpy, thermodynamicMaterial
        );
        const double temperatureError =
            std::abs(static_cast<double>(cell.temperatureKelvin) - equilibrium.temperatureKelvin);
        const double solidFractionError =
            std::abs(static_cast<double>(cell.solidFraction) - equilibrium.solidFraction);
        if (temperatureError > 1.0 || solidFractionError > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-pass-plan] FAILED (%s): planet cell %zu out of phase equilibrium (dT=%.3f K, dPhi=%.4f)\n",
                scenarioLabel,
                cellIndex,
                temperatureError,
                solidFractionError
            );
            return false;
        }
    }

    std::vector<engine::gpu::GpuSurfaceCellState> surfaceCells;
    if (!gpuSimulationEngine.downloadActiveSurfaceStates(surfaceCells) || surfaceCells.empty()) {
        std::fprintf(stderr, "[test-pass-plan] FAILED (%s): unable to download GPU surface states\n", scenarioLabel);
        return false;
    }
    const std::size_t surfaceStride = std::max<std::size_t>(1U, surfaceCells.size() / 64U);
    for (std::size_t cellIndex = 0U; cellIndex < surfaceCells.size(); cellIndex += surfaceStride) {
        const auto& cell = surfaceCells[cellIndex];
        const double depthMeters = static_cast<double>(cell.fluidDepthMeters);
        if (depthMeters <= 1.0e-3) {
            continue;
        }
        const double specificEnthalpy =
            (static_cast<double>(cell.depthTemperatureProduct) +
             static_cast<double>(cell.depthTemperatureProductLow)) /
            depthMeters;
        const std::uint32_t materialSlot =
            (cell.thermodynamicMaterialIndex >= 0.0f)
                ? static_cast<std::uint32_t>(std::lround(static_cast<double>(cell.thermodynamicMaterialIndex)))
                : static_cast<std::uint32_t>(std::lround(static_cast<double>(cell.gpuMaterialIndex)));
        const auto thermodynamicMaterial = simulation::material::resolveThermodynamicMaterialIdentifier(
            simulation::material::decodeGpuMaterialTableIndex(materialSlot)
        );
        const auto equilibrium = simulation::material::equilibratePhaseFromEnthalpy(
            specificEnthalpy, thermodynamicMaterial
        );
        const double temperatureError =
            std::abs(static_cast<double>(cell.temperatureKelvin) - equilibrium.temperatureKelvin);
        const double solidFractionError =
            std::abs(static_cast<double>(cell.solidFraction) - equilibrium.solidFraction);
        if (temperatureError > 1.0 || solidFractionError > 1.0e-3) {
            std::fprintf(
                stderr,
                "[test-pass-plan] FAILED (%s): surface cell %zu out of phase equilibrium (dT=%.3f K, dPhi=%.4f)\n",
                scenarioLabel,
                cellIndex,
                temperatureError,
                solidFractionError
            );
            return false;
        }
    }
    return true;
}

struct ToggleScenario {
    const char* label;
    bool enableRadiativeCooling;
    bool enableSolarInsolation;
    bool enableCoriolisForce;
    bool enableRadiogenicDecay;
    simulation::planet::PlanetPhysicsToggles physicsToggles;
};

} // namespace

bool verifyProductionPassPlanContracts136(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace derivean::simulation;
    using namespace derivean::simulation::pipeline;

    // 1. Verify startup compilation with non-default disabled toggles as well as live runtime toggle switching
    //    across all combinations (all on, cooling off, solar off, geothermal off, Exp A only, all thermal off).
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(42ULL);
    worldState.planetConfiguration.enableRadiativeCoolingToSpace = false;
    worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::SurfaceVoxels);
    worldState.cameraState.surfacePitchRadians = -0.35f;

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        std::fprintf(stderr, "[test-pass-plan] FAILED: GpuSimulationEngine::initialize failed for disabled cooling\n");
        return false;
    }

    const CompiledProductionSimulationPlan initialExpectedPlan =
        compileProductionSimulationPlan(worldState.planetConfiguration);
    if (!gpuSimulationEngine.compiledExecutionPlan().isValid ||
        gpuSimulationEngine.compiledExecutionPlan().toggleState != initialExpectedPlan.toggleState ||
        gpuSimulationEngine.compiledExecutionPlan().planetStepGraph.activeDispatchPassIdentifierMask !=
            initialExpectedPlan.planetStepGraph.activeDispatchPassIdentifierMask) {
        std::fprintf(stderr, "[test-pass-plan] FAILED: startup compiled plan did not match active PlanetConfiguration\n");
        gpuSimulationEngine.shutdown();
        return false;
    }

    const auto probeRay = engine::camera::computeCameraRayFromNormalizedScreen(
        worldState.cameraState, engine::camera::ViewMode::SurfaceVoxels, 16.0f / 10.0f, 0.5f, 0.5f
    );

    const std::array<ToggleScenario, 8> scenarios = {{
        {"all_enabled", true, true, true, true, {true, true, true, false}},
        {"radiative_cooling_off", false, true, true, true, {true, true, true, false}},
        {"solar_only_heating_143", false, true, true, false, {false, false, false, false}},
        {"solar_insolation_off", true, false, true, true, {true, true, true, false}},
        {"interior_geothermal_off", true, true, true, true, {false, false, false, false}},
        {"experiment_a_only", true, true, false, true, {true, false, false, false}},
        {"radiogenic_only_166", false, false, false, true, {false, false, false, false}},
        {"all_thermal_and_coriolis_off", false, false, false, false, {false, false, false, false}},
    }};

    for (const ToggleScenario& scenario : scenarios) {
        worldState.planetConfiguration.enableRadiativeCoolingToSpace = scenario.enableRadiativeCooling;
        worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation = scenario.enableSolarInsolation;
        worldState.planetConfiguration.astronomyConfiguration.enableCoriolisForce = scenario.enableCoriolisForce;
        worldState.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = scenario.enableRadiogenicDecay;
        planet::applyPlanetPhysicsToggles(worldState.planetConfiguration, scenario.physicsToggles);

        const CompiledProductionSimulationPlan expectedPlan =
            compileProductionSimulationPlan(worldState.planetConfiguration);
        if (!expectedPlan.isValid) {
            std::fprintf(stderr, "[test-pass-plan] FAILED (%s): expected production plan invalid\n", scenario.label);
            gpuSimulationEngine.shutdown();
            return false;
        }

        // Dispatch a real live frame (PlanetStep + SurfaceStep) followed by a real radiative jump
        // (PlanetRadiativeJump + SurfaceRadiativeJump) on GPU.
        const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(worldState, 0.016);
        SDL_GPUCommandBuffer* frameCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchFrameSimulation(
            frameCommandBuffer, worldState, stepDeltaSeconds, probeRay.origin, probeRay.directionUnit, false
        );
        SDL_SubmitGPUCommandBuffer(frameCommandBuffer);

        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        gpuSimulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, 3600.0);
        SDL_SubmitGPUCommandBuffer(jumpCommandBuffer);
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());

        const auto& livePlan = gpuSimulationEngine.compiledExecutionPlan();
        const auto& dispatchTrace = gpuSimulationEngine.executionDispatchTrace();
        const bool masksMatch =
            livePlan.isValid &&
            livePlan.toggleState == expectedPlan.toggleState &&
            dispatchTrace.lastPlanetStepPassMask == expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask &&
            dispatchTrace.lastPlanetRadiativeJumpPassMask ==
                expectedPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask &&
            dispatchTrace.lastSurfaceStepPassMask == expectedPlan.surfaceStepGraph.activeDispatchPassIdentifierMask &&
            dispatchTrace.lastSurfaceRadiativeJumpPassMask ==
                expectedPlan.surfaceRadiativeJumpGraph.activeDispatchPassIdentifierMask;
        if (!masksMatch) {
            std::fprintf(
                stderr,
                "[test-pass-plan] FAILED (%s): GPU dispatch mask drifted from compiled graph "
                "(planet=0x%llx/0x%llx, planetJump=0x%llx/0x%llx, surface=0x%llx/0x%llx, surfaceJump=0x%llx/0x%llx)\n",
                scenario.label,
                static_cast<unsigned long long>(dispatchTrace.lastPlanetStepPassMask),
                static_cast<unsigned long long>(expectedPlan.planetStepGraph.activeDispatchPassIdentifierMask),
                static_cast<unsigned long long>(dispatchTrace.lastPlanetRadiativeJumpPassMask),
                static_cast<unsigned long long>(expectedPlan.planetRadiativeJumpGraph.activeDispatchPassIdentifierMask),
                static_cast<unsigned long long>(dispatchTrace.lastSurfaceStepPassMask),
                static_cast<unsigned long long>(expectedPlan.surfaceStepGraph.activeDispatchPassIdentifierMask),
                static_cast<unsigned long long>(dispatchTrace.lastSurfaceRadiativeJumpPassMask),
                static_cast<unsigned long long>(expectedPlan.surfaceRadiativeJumpGraph.activeDispatchPassIdentifierMask)
            );
            gpuSimulationEngine.shutdown();
            return false;
        }
    }

    if (!verifyDownloadedStatesEquilibrated(gpuSimulationEngine, "post_toggle_sweep")) {
        gpuSimulationEngine.shutdown();
        return false;
    }
    gpuSimulationEngine.shutdown();

    // 2. Verify that mutating the production plan to drop mandatory phase equilibration is caught and
    //    rejected by both the production plan compiler and installValidatedProductionSimulationPlan even
    //    when individual physics processes are disabled.
    const auto planetSpecifications = productionPlanetStepPassSpecifications();
    const auto planetJumpSpecifications = productionPlanetRadiativeJumpPassSpecifications();
    const auto surfaceSpecifications = productionSurfaceStepPassSpecifications();
    const auto surfaceJumpSpecifications = productionSurfaceRadiativeJumpPassSpecifications();

    const auto mutatedPlanetSpecifications =
        removePassAndRewire(planetSpecifications, "planet_thermodynamic_equilibration");
    const auto mutatedPlanetJumpSpecifications =
        removePassAndRewire(planetJumpSpecifications, "thermodynamic_phase_equilibration");
    const auto mutatedSurfaceSpecifications =
        removePassAndRewire(surfaceSpecifications, "surface_radiative_thermodynamic_equilibration");
    const auto mutatedSurfaceContinuumSpecifications =
        removePassAndRewire(surfaceSpecifications, "surface_thermodynamic_equilibration");

    render::simulation::GpuSimulationResources guardResources{};
    const CompiledProductionSimulationPlan validBaselinePlan =
        compileProductionSimulationPlan(planet::PlanetConfiguration{});
    if (!render::simulation::installValidatedProductionSimulationPlan(guardResources, validBaselinePlan)) {
        std::fprintf(stderr, "[test-pass-plan] FAILED: valid baseline plan was rejected by installer\n");
        return false;
    }

    for (const ToggleScenario& scenario : scenarios) {
        planet::PlanetConfiguration configuration{};
        configuration.enableRadiativeCoolingToSpace = scenario.enableRadiativeCooling;
        configuration.astronomyConfiguration.enableSolarInsolation = scenario.enableSolarInsolation;
        configuration.astronomyConfiguration.enableCoriolisForce = scenario.enableCoriolisForce;
        configuration.interiorConfiguration.enableRadiogenicDecay = scenario.enableRadiogenicDecay;
        planet::applyPlanetPhysicsToggles(configuration, scenario.physicsToggles);
        const SimulationPlanToggleState toggleState = extractSimulationPlanToggleState(configuration);

        const CompiledProductionSimulationPlan badPlanetPlan = compileProductionSimulationPlanFromSpecifications(
            toggleState,
            mutatedPlanetSpecifications,
            planetJumpSpecifications,
            surfaceSpecifications,
            surfaceJumpSpecifications
        );
        const CompiledProductionSimulationPlan badSurfaceContinuumPlan =
            compileProductionSimulationPlanFromSpecifications(
                toggleState,
                planetSpecifications,
                planetJumpSpecifications,
                mutatedSurfaceContinuumSpecifications,
                surfaceJumpSpecifications
            );
        if (badPlanetPlan.isValid ||
            badSurfaceContinuumPlan.isValid ||
            render::simulation::installValidatedProductionSimulationPlan(guardResources, badPlanetPlan) ||
            render::simulation::installValidatedProductionSimulationPlan(guardResources, badSurfaceContinuumPlan)) {
            std::fprintf(
                stderr,
                "[test-pass-plan] FAILED (%s): missing continuum equilibration was not rejected\n",
                scenario.label
            );
            return false;
        }

        if (toggleState.enableRadiativeCoolingToSpace ||
            toggleState.enableSolarInsolation ||
            toggleState.enableInteriorGeothermalHeat) {
            const CompiledProductionSimulationPlan badJumpPlan = compileProductionSimulationPlanFromSpecifications(
                toggleState,
                planetSpecifications,
                mutatedPlanetJumpSpecifications,
                surfaceSpecifications,
                surfaceJumpSpecifications
            );
            const CompiledProductionSimulationPlan badSurfaceThermalPlan =
                compileProductionSimulationPlanFromSpecifications(
                    toggleState,
                    planetSpecifications,
                    planetJumpSpecifications,
                    mutatedSurfaceSpecifications,
                    surfaceJumpSpecifications
                );
            if (badJumpPlan.isValid ||
                badSurfaceThermalPlan.isValid ||
                render::simulation::installValidatedProductionSimulationPlan(guardResources, badJumpPlan) ||
                render::simulation::installValidatedProductionSimulationPlan(guardResources, badSurfaceThermalPlan)) {
                std::fprintf(
                    stderr,
                    "[test-pass-plan] FAILED (%s): missing thermal equilibration was not rejected\n",
                    scenario.label
                );
                return false;
            }
        }
    }

    if (!guardResources.executionPlan.isValid ||
        guardResources.executionPlan.toggleState != validBaselinePlan.toggleState) {
        std::fprintf(stderr, "[test-pass-plan] FAILED: failed plan installation corrupted live plan\n");
        return false;
    }

    std::printf("[test-pass-plan] PASS (#136 production GPU pass-plan parity & missing-equilibration rejection)\n");
    return true;
}

} // namespace derivean::application::test
