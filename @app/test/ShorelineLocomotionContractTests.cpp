// Shoreline cases share the same GPU patch fixture and production locomotion entry point (542 lines).
#include "GpuContractTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "player/locomotion/constant/PlayerLocomotionConstants.hpp"
#include "player/locomotion/fn/StepPlayerLocomotion.hpp"
#include "player/type/PlayerLocomotionCommand.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/transition/fn/MoveSurfaceCameraAndReanchor.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

namespace {

bool refreshShorelineProbe(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world
) {
    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    if (commands == nullptr) {
        return false;
    }
    simulationEngine.beginFrameSubmission(commands, world);
    simulationEngine.dispatchFrameSimulation(
        commands, world, 0.0, world.cameraState.surfacePositionMeters, {0.0f, -1.0f, 0.0f}, false
    );
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commands);
    simulationEngine.trackSubmittedFence(fence, false, &world);
    if (fence == nullptr) {
        return false;
    }
    simulationEngine.pollCompletedReadbacks(world, true);
    return world.latestSurfaceProbeResult.patchValidFlag > 0.5f;
}

bool verifyLiquidContactMovement(
    const render::device::GraphicsDevice& graphicsDevice,
    render::simulation::GpuSimulationEngine& simulationEngine,
    engine::world::SimulationWorldState& world
) {
    using namespace engine;
    constexpr double frameSeconds = 1.0 / 60.0;
    constexpr float dryWalkStepMeters = player::kPlayerWalkSpeedMetersPerSecond * frameSeconds;
    constexpr float distanceToleranceMeters = 1.0e-4f;
    const float eyeHeightMeters = world.cameraState.eyeHeightAboveSurfaceMeters;
    const float freeFallSpeed = -static_cast<float>(world.planetConfiguration.surfaceGravityMetersPerSecondSquared * frameSeconds);
    player::PlayerLocomotionCommand forward{};
    forward.forwardInput = 1.0f;
    bool passed = true;
    for (const float feetElevationMeters : {5.0f, 0.03f, -1.2f}) {
        const bool submerged = feetElevationMeters < 0.0f;
        const float eastMeters = -1.0f;
        world.cameraState.surfacePositionMeters = {eastMeters, eyeHeightMeters + feetElevationMeters, 0.0f};
        world.playerLocomotion = {};
        if (!refreshShorelineProbe(graphicsDevice, simulationEngine, world)) return false;
        const auto& probe = world.latestSurfaceProbeResult;
        if (probe.footMobileFluidDepthMeters < 3.9f || probe.footFlowVelocityEastMetersPerSecond < 0.9f ||
            std::abs(probe.footCenterSurfaceHeightMeters) > distanceToleranceMeters) return false;

        player::stepPlayerLocomotion(world, forward, frameSeconds);
        const float forwardMeters = -world.cameraState.surfacePositionMeters.z;
        const float driftMeters = world.cameraState.surfacePositionMeters.x - eastMeters;
        const float verticalSpeed = world.playerLocomotion.verticalVelocityMetersPerSecond;
        const bool motionPassed = submerged
            ? forwardMeters > 0.0f && forwardMeters < dryWalkStepMeters * 0.8f && driftMeters > 0.005f
            : std::abs(forwardMeters - dryWalkStepMeters) < distanceToleranceMeters &&
              std::abs(driftMeters) < distanceToleranceMeters &&
              (feetElevationMeters < 1.0f || std::abs(verticalSpeed - freeFallSpeed) < 1.0e-4f);
        passed &= motionPassed;
        std::printf(
            "[test-325] water feet=%+.2f m: forward=%.5f m drift=%.5f m vertical=%+.5f m/s (%s)\n",
            feetElevationMeters, forwardMeters, driftMeters, verticalSpeed, motionPassed ? "PASS" : "FAIL"
        );
    }

    world.cameraState.surfacePositionMeters = {1.0f, eyeHeightMeters + 5.0f, 0.0f};
    world.playerLocomotion = {};
    if (!refreshShorelineProbe(graphicsDevice, simulationEngine, world) ||
        world.latestSurfaceProbeResult.footMobileFluidDepthMeters != 0.0f ||
        std::abs(world.latestSurfaceProbeResult.footCenterSurfaceHeightMeters) > distanceToleranceMeters) return false;
    player::stepPlayerLocomotion(world, forward, frameSeconds);
    const float dryForwardMeters = -world.cameraState.surfacePositionMeters.z;
    const float dryVerticalSpeed = world.playerLocomotion.verticalVelocityMetersPerSecond;
    const bool dryPassed = std::abs(dryForwardMeters - dryWalkStepMeters) < distanceToleranceMeters &&
        std::abs(dryVerticalSpeed - freeFallSpeed) < 1.0e-4f;
    std::printf("[test-325] dry feet=+5.00 m: forward=%.5f m vertical=%+.5f m/s (%s)\n",
        dryForwardMeters, dryVerticalSpeed, dryPassed ? "PASS" : "FAIL");

    world.cameraState.surfacePositionMeters = {0.34f, eyeHeightMeters, 0.0f};
    world.playerLocomotion = {};
    world.playerLocomotion.isGrounded = true;
    if (!refreshShorelineProbe(graphicsDevice, simulationEngine, world)) return false;
    player::PlayerLocomotionCommand enterWater{};
    enterWater.rightInput = -1.0f;
    enterWater.sprintHeld = true;
    enterWater.boostHeld = true;
    player::stepPlayerLocomotion(world, enterWater, 0.05);
    const float entryFeetMeters = world.cameraState.surfacePositionMeters.y - eyeHeightMeters;
    const bool enteredWater = world.cameraState.surfacePositionMeters.x < -player::kPlayerCapsuleRadiusMeters &&
        entryFeetMeters < -0.01f;
    if (!refreshShorelineProbe(graphicsDevice, simulationEngine, world)) return false;
    player::stepPlayerLocomotion(world, forward, frameSeconds);
    const float entryForwardMeters = -world.cameraState.surfacePositionMeters.z;
    const bool entryPassed = enteredWater && entryForwardMeters > 0.0f &&
        entryForwardMeters < dryWalkStepMeters - 4.0f * distanceToleranceMeters;
    std::printf("[test-325] first submerged step: feet=%.5f m forward=%.5f m (%s)\n",
        entryFeetMeters, entryForwardMeters, entryPassed ? "PASS" : "FAIL");

    world.cameraState.surfacePositionMeters = {-0.01f, eyeHeightMeters - 0.18f, 0.0f};
    world.playerLocomotion = {};
    if (!refreshShorelineProbe(graphicsDevice, simulationEngine, world) ||
        world.latestSurfaceProbeResult.footMobileFluidDepthMeters < 3.9f) return false;
    player::PlayerLocomotionCommand leaveWater{};
    leaveWater.rightInput = 1.0f;
    leaveWater.sprintHeld = true;
    leaveWater.boostHeld = true;
    player::stepPlayerLocomotion(world, leaveWater, 0.05);
    const float landedEastMeters = world.cameraState.surfacePositionMeters.x;
    const bool landedOnShore = landedEastMeters > player::kPlayerCapsuleRadiusMeters && world.playerLocomotion.isGrounded;
    // Keep the wet probe for the first dry step, as happens while a new GPU readback is pending.
    player::stepPlayerLocomotion(world, forward, frameSeconds);
    const float shoreForwardMeters = -world.cameraState.surfacePositionMeters.z;
    const float shoreDriftMeters = world.cameraState.surfacePositionMeters.x - landedEastMeters;
    const bool shorePassed = landedOnShore && world.playerLocomotion.isGrounded &&
        std::abs(shoreForwardMeters - dryWalkStepMeters) < distanceToleranceMeters &&
        std::abs(shoreDriftMeters) < distanceToleranceMeters;
    std::printf("[test-325] first dry step after contact: shore-east=%.5f m forward=%.5f m drift=%.5f m (%s)\n",
        landedEastMeters, shoreForwardMeters, shoreDriftMeters, shorePassed ? "PASS" : "FAIL");
    return passed && dryPassed && entryPassed && shorePassed;
}

} // namespace

bool verifyShorelineLocomotion203(const render::device::GraphicsDevice& graphicsDevice) {
    using namespace engine;
    namespace matter = simulation::material;

    auto worldState = world::createInitialSimulationWorld(42ULL);
    constexpr auto water = matter::MaterialIdentifier::Water;
    constexpr auto rock = matter::MaterialIdentifier::Sandstone;
    constexpr float temperatureKelvin = 290.0f;
    worldState.planetConfiguration.primaryFluidMaterial = water;
    worldState.planetConfiguration.initialMeanTemperatureKelvin = temperatureKelvin;
    worldState.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    worldState.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    worldState.initialPlanetState = simulation::planet::initializePlanetState(worldState.planetGrid, worldState.planetConfiguration);
    worldState.currentPlanetState = worldState.initialPlanetState;
    world::switchActiveViewMode(worldState, camera::ViewMode::SurfaceVoxels);
    worldState.isSimulationPaused = true;
    worldState.cameraState.isWalkModeEnabled = true;
    worldState.cameraState.surfaceYawRadians = 0.0f;
    const float eyeHeightMeters = worldState.cameraState.eyeHeightAboveSurfaceMeters;

    render::simulation::GpuSimulationEngine simulationEngine;
    std::vector<gpu::GpuSurfaceCellState> surface;
    if (!simulationEngine.initialize(graphicsDevice, worldState) || !simulationEngine.downloadActiveSurfaceStates(surface)) {
        return false;
    }

    // The D0 reference depth puts both the water surface (west) and solid rock (east) at the same elevation.
    const auto makeColumn = [&](matter::MaterialIdentifier material, float solidFraction) {
        gpu::GpuSurfaceCellState column{};
        column.fluidDepthMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
        column.temperatureKelvin = temperatureKelvin;
        column.solidFraction = solidFraction;
        column.gpuMaterialIndex = static_cast<float>(matter::computeGpuMaterialTableIndex(material));
        column.thermodynamicMaterialIndex = column.gpuMaterialIndex;
        column.depthTemperatureProduct = static_cast<float>(
            column.fluidDepthMeters * matter::computeSpecificEnthalpyEquivalentKelvin(temperatureKelvin, material)
        );
        return column;
    };
    const auto wetColumn = makeColumn(water, 0.0f);
    const auto dryColumn = makeColumn(rock, 1.0f);
    const auto uploadShore = [&](float shoreEastMeters, bool westIsWet,
                                 float dryElevationMeters = 0.0f, float wetCurrentMetersPerSecond = 0.0f) {
        const auto shoreColumn = gpu::gpuSurfaceDomainDimension / 2U +
            static_cast<std::uint32_t>(shoreEastMeters / gpu::gpuSurfaceDomainSpacingMeters[0U]);
        auto dryShelfColumn = dryColumn;
        dryShelfColumn.bedrockElevationMeters = dryElevationMeters;
        auto wetCurrentColumn = wetColumn;
        wetCurrentColumn.momentumEastMetersSquaredPerSecond = wetColumn.fluidDepthMeters * wetCurrentMetersPerSecond;
        for (std::uint32_t north = 0U; north < gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < gpu::gpuSurfaceDomainDimension; ++east) {
                const bool wet = (east < shoreColumn) == westIsWet;
                surface[flatSurfaceIndex(0U, east, north)] = wet ? wetCurrentColumn : dryShelfColumn;
            }
        }
        return simulationEngine.uploadSurfaceStatesBlocking(surface);
    };
    if (!uploadShore(0.0f, true, 0.0f, 1.0f)) {
        return false;
    }
    const bool liquidContactMovementPassed = verifyLiquidContactMovement(graphicsDevice, simulationEngine, worldState);
    // The capsule straddles the ledge while moving away from it. Only the lower pool intersects its height.
    auto raisedWetColumn = wetColumn;
    raisedWetColumn.bedrockElevationMeters = gpu::gpuSurfaceDomainReferenceDepthMeters[0U] + 2.0f;
    raisedWetColumn.fluidDepthMeters = gpu::gpuSurfaceDomainSpacingMeters[0U];
    raisedWetColumn.depthTemperatureProduct *= raisedWetColumn.fluidDepthMeters / wetColumn.fluidDepthMeters;
    constexpr std::uint32_t raisedEastColumn = gpu::gpuSurfaceDomainDimension / 2U;
    for (std::uint32_t northColumn = 0; northColumn < gpu::gpuSurfaceDomainDimension; ++northColumn) {
        surface[flatSurfaceIndex(0U, raisedEastColumn, northColumn)] = raisedWetColumn;
    }
    constexpr float straddlingEastMeters = -0.25f;
    worldState.cameraState.surfacePositionMeters = {straddlingEastMeters, eyeHeightMeters - 1.2f, 0.0f};
    worldState.playerLocomotion = {};
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) return false;
    const auto& straddlingProbe = worldState.latestSurfaceProbeResult;
    const bool poolsMeasured = straddlingProbe.footMobileFluidDepthMeters > 3.9f &&
        *std::max_element(straddlingProbe.localSurfaceHeightPatch.begin(), straddlingProbe.localSurfaceHeightPatch.end()) > 2.0f;
    player::PlayerLocomotionCommand leaveLedge{};
    leaveLedge.rightInput = -1.0f;
    player::stepPlayerLocomotion(worldState, leaveLedge, 1.0 / 60.0);
    const float lowerPoolStepMeters = straddlingEastMeters - worldState.cameraState.surfacePositionMeters.x;
    const bool lowerPoolPassed = poolsMeasured && lowerPoolStepMeters > 0.0f &&
        lowerPoolStepMeters < 0.8f * player::kPlayerWalkSpeedMetersPerSecond / 60.0f;
    std::printf("[test-325] lower pool below an elevated wet neighbor: west=%.5f m (%s)\n",
        lowerPoolStepMeters, lowerPoolPassed ? "PASS" : "FAIL");

    if (!uploadShore(0.0f, true)) return false;

    bool allCasesPassed = true;
    for (const bool startsInWater : {true, false}) {
        for (const bool swimInputHeld : {true, false}) {
            worldState.cameraState.surfacePositionMeters = {startsInWater ? -0.01f : 0.01f, eyeHeightMeters, 0.0f};
            worldState.playerLocomotion = {};
            worldState.playerLocomotion.isGrounded = true;
            if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState) ||
                ((worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters > 0.05f) != startsInWater)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#203 shoreline start probe)\n");
                return false;
            }

            player::PlayerLocomotionCommand command{};
            command.rightInput = startsInWater ? 1.0f : -1.0f;
            command.sprintHeld = true;
            command.boostHeld = true;
            // A held Space after its press edge was consumed can swim, but it cannot request a new land jump.
            command.ascendInput = swimInputHeld ? 1.0f : 0.0f;
            player::stepPlayerLocomotion(worldState, command, 0.05);
            const float destinationEastMeters = worldState.cameraState.surfacePositionMeters.x;
            const float feetElevationMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
            const float verticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
            const bool grounded = worldState.playerLocomotion.isGrounded;

            if (startsInWater && swimInputHeld) {
                // A frame with no movement can still reuse the earlier wet probe.
                command.rightInput = 0.0f;
                player::stepPlayerLocomotion(worldState, command, 0.05);
                const float delayedFeetMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
                const float delayedVerticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
                const bool delayedProbePassed = worldState.playerLocomotion.isGrounded &&
                    std::abs(delayedFeetMeters) < 1.0e-3f && std::abs(delayedVerticalSpeed) < 1.0e-5f;
                allCasesPassed &= delayedProbePassed;
                std::printf("[test-gpu] #203 shoreline delayed probe: feet=%.3f m vertical=%.3f m/s (%s)\n",
                            delayedFeetMeters, delayedVerticalSpeed, delayedProbePassed ? "PASS" : "FAIL");
            }

            if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
                std::fprintf(stderr, "[test-gpu] FAILED (#203 shoreline destination probe)\n");
                return false;
            }
            const float destinationLiquidDepth = worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters;
            const bool crossedShoreline = (startsInWater ? destinationEastMeters : -destinationEastMeters) >
                player::kPlayerCapsuleRadiusMeters;
            const bool correctDestinationMedium = (destinationLiquidDepth > 0.05f) != startsInWater;
            const bool correctVerticalResponse = startsInWater
                ? (grounded && std::abs(verticalSpeed) < 1.0e-5f && std::abs(feetElevationMeters) < 1.0e-3f)
                : (!grounded && (swimInputHeld ? verticalSpeed > 1.0f : verticalSpeed < -0.1f));
            const bool passed = crossedShoreline && correctDestinationMedium && correctVerticalResponse;
            allCasesPassed &= passed;
            std::printf(
                "[test-gpu] #203 shoreline %s Space=%d: east=%.3f m water=%.3f m feet=%.3f m vertical=%.3f m/s (%s)\n",
                startsInWater ? "water-to-land" : "land-to-water", swimInputHeld, destinationEastMeters,
                destinationLiquidDepth, feetElevationMeters, verticalSpeed, passed ? "PASS" : "FAIL"
            );
        }
    }
    // With the capsule straddling a level shore, the solid side does not erase the water below the other side.
    constexpr float partialCrossingStartEastMeters = 0.10f;
    worldState.cameraState.surfacePositionMeters = {partialCrossingStartEastMeters, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    worldState.playerLocomotion.isGrounded = true;
    if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    player::PlayerLocomotionCommand enterWater{};
    enterWater.rightInput = -1.0f;
    enterWater.sprintHeld = true;
    enterWater.ascendInput = 1.0f;
    player::stepPlayerLocomotion(
        worldState, enterWater, 2.0 * partialCrossingStartEastMeters / player::kPlayerSprintSpeedMetersPerSecond
    );
    const float partialDestinationEastMeters = worldState.cameraState.surfacePositionMeters.x;
    const float partialVerticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    const bool partialCrossingPassed = partialDestinationEastMeters < 0.0f &&
        partialDestinationEastMeters > -player::kPlayerCapsuleRadiusMeters && partialVerticalSpeed > 0.3f;
    std::printf("[test-gpu] #203 shoreline straddle: east=%.3f m vertical=%.3f m/s (%s)\n",
                partialDestinationEastMeters, partialVerticalSpeed, partialCrossingPassed ? "PASS" : "FAIL");
    // A lower dry shelf provides the support after leaving water at the old surface height.
    constexpr float lowerShelfElevationMeters = -0.15f;
    worldState.cameraState.surfacePositionMeters = {-0.01f, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    worldState.playerLocomotion.isGrounded = true;
    if (!uploadShore(0.0f, true, lowerShelfElevationMeters) ||
        !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    player::PlayerLocomotionCommand leaveWater{};
    leaveWater.rightInput = 1.0f;
    leaveWater.sprintHeld = true;
    leaveWater.boostHeld = true;
    leaveWater.ascendInput = 1.0f;
    player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
    const float lowerShelfFeetMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
    auto stayOnLowerShelf = leaveWater;
    stayOnLowerShelf.rightInput = 0.0f;
    player::stepPlayerLocomotion(worldState, stayOnLowerShelf, 0.05);
    const float delayedLowerShelfFeetMeters = worldState.cameraState.surfacePositionMeters.y - eyeHeightMeters;
    const bool lowerShelfPassed = worldState.cameraState.surfacePositionMeters.x > player::kPlayerCapsuleRadiusMeters &&
        worldState.playerLocomotion.isGrounded &&
        std::abs(worldState.playerLocomotion.verticalVelocityMetersPerSecond) < 1.0e-5f &&
        std::abs(lowerShelfFeetMeters - lowerShelfElevationMeters) < 1.0e-3f &&
        std::abs(delayedLowerShelfFeetMeters - lowerShelfElevationMeters) < 1.0e-3f;
    std::printf("[test-gpu] #203 shoreline lower shelf: feet=%.3f m, delayed=%.3f m (%s)\n",
                lowerShelfFeetMeters, delayedLowerShelfFeetMeters, lowerShelfPassed ? "PASS" : "FAIL");
    // The independently pooled coarse maxima can agree even when the destination is entirely in water.
    // The fine patch ends at 2 m. The 2–3 m coarse bin spans the dry shelf beginning at 2.75 m.
    constexpr float coarseShoreEastMeters = 2.75f;
    worldState.cameraState.surfacePositionMeters = {0.0f, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    if (!uploadShore(coarseShoreEastMeters, true) ||
        !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    worldState.cameraState.surfacePositionMeters.x = 1.60f;
    player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
    const float coarseDestinationEastMeters = worldState.cameraState.surfacePositionMeters.x;
    const float coarseVerticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    const bool coarseFallbackPassed =
        coarseDestinationEastMeters - player::kPlayerCapsuleRadiusMeters >= gpu::kGpuSurfaceProbeFinePatchHalfSpanMeters - 1.0e-3f &&
        coarseDestinationEastMeters + player::kPlayerCapsuleRadiusMeters < coarseShoreEastMeters &&
        coarseVerticalSpeed > 1.0f;
    std::printf("[test-gpu] #203 shoreline coarse fallback: east=%.3f m vertical=%.3f m/s (%s)\n",
                coarseDestinationEastMeters, coarseVerticalSpeed, coarseFallbackPassed ? "PASS" : "FAIL");
    bool knownCoarseCasesPassed = true;
    for (const bool startsInWater : {true, false}) {
        // Put both destinations beyond fine coverage, and far enough from shore to exclude every mixed bin.
        const float coastEastMeters = startsInWater ? 2.75f : 2.0f;
        worldState.cameraState.surfacePositionMeters = {0.0f, eyeHeightMeters, 0.0f};
        worldState.playerLocomotion = {};
        if (!uploadShore(coastEastMeters, startsInWater) ||
            !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
            return false;
        }
        worldState.cameraState.surfacePositionMeters.x = startsInWater ? 2.64f : 1.65f;
        player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
        const float destinationEastMeters = worldState.cameraState.surfacePositionMeters.x;
        const float verticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
        const bool reachedCoarseDestination = destinationEastMeters - player::kPlayerCapsuleRadiusMeters >
            (startsInWater ? 3.0f : gpu::kGpuSurfaceProbeFinePatchHalfSpanMeters);
        if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
            return false;
        }
        const float actualLiquidDepth = worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters;
        const bool knownCoarseCasePassed = reachedCoarseDestination &&
            ((actualLiquidDepth > 0.05f) != startsInWater) &&
            (startsInWater ? std::abs(verticalSpeed) < 1.0e-5f : verticalSpeed > 1.0f);
        knownCoarseCasesPassed &= knownCoarseCasePassed;
        std::printf("[test-gpu] #203 shoreline coarse %s: east=%.3f m water=%.3f m vertical=%.3f m/s (%s)\n",
                    startsInWater ? "water-to-land" : "land-to-water",
                    destinationEastMeters, actualLiquidDepth, verticalSpeed, knownCoarseCasePassed ? "PASS" : "FAIL");
    }
    // A tall wet column elsewhere in a pooled bin cannot replace a known dry foot sample.
    if (!uploadShore(3.75f, false)) {
        return false;
    }
    const auto crestStartColumn = gpu::gpuSurfaceDomainDimension / 2U + 16U;
    auto wetCrestColumn = wetColumn;
    wetCrestColumn.bedrockElevationMeters = 0.20f;
    for (std::uint32_t north = 0U; north < gpu::gpuSurfaceDomainDimension; ++north) {
        for (std::uint32_t east = crestStartColumn; east < crestStartColumn + 2U; ++east) {
            surface[flatSurfaceIndex(0U, east, north)] = wetCrestColumn;
        }
    }
    worldState.cameraState.surfacePositionMeters = {0.0f, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    worldState.cameraState.surfacePositionMeters.x = 2.70f;
    player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
    const float mixedDryDestinationEast = worldState.cameraState.surfacePositionMeters.x;
    const float mixedDryVerticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    const bool mixedDryPassed = mixedDryDestinationEast - player::kPlayerCapsuleRadiusMeters > 3.0f &&
        mixedDryDestinationEast + player::kPlayerCapsuleRadiusMeters < 3.75f &&
        std::abs(mixedDryVerticalSpeed) < 1.0e-5f;
    std::printf("[test-gpu] #203 shoreline mixed dry fallback: east=%.3f m vertical=%.3f m/s (%s)\n",
                mixedDryDestinationEast, mixedDryVerticalSpeed, mixedDryPassed ? "PASS" : "FAIL");
    // Retain a wet probe while crossing the mixed 3–4 m bin. Both destinations are outside the fine patch.
    constexpr float staleWetShoreEastMeters = 3.125f;
    if (!uploadShore(staleWetShoreEastMeters, true)) {
        return false;
    }
    bool staleWetCasesPassed = true;
    for (const bool overlapsWater : {false, true}) {
        worldState.cameraState.surfacePositionMeters = {0.0f, eyeHeightMeters, 0.0f};
        worldState.playerLocomotion = {};
        if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState) ||
            worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters < 3.0f) {
            return false;
        }
        worldState.cameraState.surfacePositionMeters.x = overlapsWater ? 2.61f : 3.05f;
        player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
        const float destinationEastMeters = worldState.cameraState.surfacePositionMeters.x;
        const float westernCapsuleEdgeMeters = destinationEastMeters - player::kPlayerCapsuleRadiusMeters;
        const float verticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
        bool correctMedium = westernCapsuleEdgeMeters > 3.0f &&
            (westernCapsuleEdgeMeters < staleWetShoreEastMeters) == overlapsWater &&
            (overlapsWater ? verticalSpeed > 1.0f : std::abs(verticalSpeed) < 1.0e-5f);
        if (!overlapsWater) {
            auto holdSwim = leaveWater;
            holdSwim.rightInput = 0.0f;
            player::stepPlayerLocomotion(worldState, holdSwim, 0.05);
            correctMedium &= std::abs(worldState.playerLocomotion.verticalVelocityMetersPerSecond) < 1.0e-5f;
            if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
                return false;
            }
            correctMedium &= worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters == 0.0f;
        }
        staleWetCasesPassed &= correctMedium;
        std::printf("[test-gpu] #203 stale wet probe to %s mixed bin: east=%.3f m west=%.3f m vertical=%.3f m/s (%s)\n",
                    overlapsWater ? "wet" : "dry", destinationEastMeters, westernCapsuleEdgeMeters,
                    verticalSpeed, correctMedium ? "PASS" : "FAIL");
    }
    // With a probe offset by half a D0 column, the ninth column is the only water in the 2.0625–3.0625 m bin.
    // Neither capsule overlaps the next all-wet bin, and the old foot probe itself is dry.
    constexpr float unalignedProbeCenterMeters = 0.0625f;
    constexpr float unalignedShoreEastMeters = 3.0f;
    if (!uploadShore(unalignedShoreEastMeters, false)) {
        return false;
    }
    bool unalignedCasesPassed = true;
    for (const bool overlapsWater : {false, true}) {
        worldState.cameraState.surfacePositionMeters = {unalignedProbeCenterMeters, eyeHeightMeters, -unalignedProbeCenterMeters};
        worldState.playerLocomotion = {};
        if (!refreshShorelineProbe(graphicsDevice, simulationEngine, worldState) ||
            worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters != 0.0f) {
            return false;
        }
        worldState.cameraState.surfacePositionMeters.x = overlapsWater ? 2.72f : 2.67f;
        auto holdSwim = leaveWater;
        holdSwim.rightInput = 0.0f;
        player::stepPlayerLocomotion(worldState, holdSwim, 0.05);
        const float easternCapsuleEdgeMeters = worldState.cameraState.surfacePositionMeters.x + player::kPlayerCapsuleRadiusMeters;
        const float verticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
        const bool passed = easternCapsuleEdgeMeters < unalignedShoreEastMeters + unalignedProbeCenterMeters &&
            (easternCapsuleEdgeMeters > unalignedShoreEastMeters) == overlapsWater &&
            (overlapsWater ? verticalSpeed > 1.0f : std::abs(verticalSpeed) < 1.0e-5f);
        unalignedCasesPassed &= passed;
        std::printf("[test-gpu] #203 unaligned probe %s ninth column: east edge=%.3f m vertical=%.3f m/s (%s)\n",
                    overlapsWater ? "reaches" : "misses", easternCapsuleEdgeMeters, verticalSpeed, passed ? "PASS" : "FAIL");
    }
    // A lower pool at the far end of the same coarse bin must leave the contacted column's surface intact.
    if (!uploadShore(staleWetShoreEastMeters, true)) {
        return false;
    }
    auto lowPoolColumn = wetColumn;
    lowPoolColumn.bedrockElevationMeters = -4.0f;
    constexpr float lowPoolEastMeters = 3.875f;
    const auto lowPoolEastColumn = gpu::gpuSurfaceDomainDimension / 2U +
        static_cast<std::uint32_t>(lowPoolEastMeters / gpu::gpuSurfaceDomainSpacingMeters[0U]);
    for (std::uint32_t northColumn = 0; northColumn < gpu::gpuSurfaceDomainDimension; ++northColumn) {
        surface[flatSurfaceIndex(0U, lowPoolEastColumn, northColumn)] = lowPoolColumn;
    }
    worldState.cameraState.surfacePositionMeters = {0.0f, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    if (!simulationEngine.uploadSurfaceStatesBlocking(surface) ||
        !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState)) {
        return false;
    }
    worldState.cameraState.surfacePositionMeters.x = 2.61f;
    player::stepPlayerLocomotion(worldState, leaveWater, 0.05);
    const float nearPoolVerticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
    const float nearPoolEastMeters = worldState.cameraState.surfacePositionMeters.x;
    const bool nearbyPoolPassed = nearPoolEastMeters - player::kPlayerCapsuleRadiusMeters < staleWetShoreEastMeters &&
        nearPoolEastMeters + player::kPlayerCapsuleRadiusMeters < lowPoolEastMeters && nearPoolVerticalSpeed > 1.0f;
    std::printf("[test-gpu] #203 local wet column beside a lower pool: east=%.3f m vertical=%.3f m/s (%s)\n",
                nearPoolEastMeters, nearPoolVerticalSpeed, nearbyPoolPassed ? "PASS" : "FAIL");

    // Reuse a wet probe across an actual integer-voxel anchor translation. Its old patch center lies
    // just below a D0 edge, where flooring again after translating can move the sampled columns.
    constexpr float reanchorProbeEastMeters = 3.874998092651367f;
    constexpr float reanchorEastMeters = 4.0f;
    constexpr float reanchorShoreEastMeters = 1.0f;
    worldState.cameraState.surfacePositionMeters = {reanchorProbeEastMeters, eyeHeightMeters, 0.0f};
    worldState.playerLocomotion = {};
    if (!uploadShore(reanchorShoreEastMeters, false) || !refreshShorelineProbe(graphicsDevice, simulationEngine, worldState) ||
        worldState.latestSurfaceProbeResult.footMobileFluidDepthMeters < 3.0f) {
        return false;
    }
    const auto oldAnchorGeneration = worldState.surfaceAnchorGeneration;
    world::moveSurfaceCameraAndReanchor(worldState, reanchorEastMeters - reanchorProbeEastMeters, 0.0f, 0.0f);
    bool reanchorCasesPassed = worldState.surfaceAnchorGeneration == oldAnchorGeneration + 1U &&
        std::abs(worldState.latestSurfaceProbeResult.patchCenterEastMeters - (reanchorProbeEastMeters - reanchorEastMeters)) < 1.0e-6f;
    for (const bool overlapsWater : {false, true}) {
        const float destinationEastInOldAnchorMeters = overlapsWater ? 0.73f : 0.64f;
        worldState.cameraState.surfacePositionMeters = {destinationEastInOldAnchorMeters - reanchorEastMeters, eyeHeightMeters, -0.0625f};
        worldState.playerLocomotion = {};
        auto holdSwim = leaveWater;
        holdSwim.rightInput = 0.0f;
        player::stepPlayerLocomotion(worldState, holdSwim, 0.05);
        const float verticalSpeed = worldState.playerLocomotion.verticalVelocityMetersPerSecond;
        const bool passed = overlapsWater ? verticalSpeed > 1.0f : std::abs(verticalSpeed) < 1.0e-5f;
        reanchorCasesPassed &= passed;
        std::printf("[test-gpu] #203 translated stale probe to %s capsule: east=%.3f m vertical=%.3f m/s (%s)\n",
                    overlapsWater ? "wet" : "dry", destinationEastInOldAnchorMeters, verticalSpeed, passed ? "PASS" : "FAIL");
    }
    return liquidContactMovementPassed && lowerPoolPassed && allCasesPassed && partialCrossingPassed && lowerShelfPassed && coarseFallbackPassed &&
        knownCoarseCasesPassed && mixedDryPassed && staleWetCasesPassed && unalignedCasesPassed &&
        nearbyPoolPassed && reanchorCasesPassed;
}

} // namespace derivean::application::test
