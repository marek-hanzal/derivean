#include "SurfaceFlightControlsTests.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "planet-surface-input/fn/HandlePlanetSurfaceInput.hpp"
#include "planet-surface-teleport/service/SurfaceTeleport.hpp"
#include "planet-surface/fn/PublishPlanetCoolingSnapshot.hpp"
#include "planet-surface/schema/PlanetSurfaceSessionState.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/InitializeSecularThermalPlanet.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "surface-chunk-stream/fn/UpdateSurfaceChunkStream.hpp"
#include "surface-destination/fn/SurfaceDestination.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flight-speed/fn/SurfaceFlightSpeed.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "thermal-globe/PreviewSpaceSkyFixture.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

namespace derivean::application::test {

namespace {

using namespace engine::surfaceExplorer;
constexpr double radiusMeters = simulation::secularThermal::planetReferenceRadiusMeters;

} // namespace

bool verifySurfaceFlightControls() {
    engine::surfaceExplorer::SurfacePlayerCollision collision;
    SurfaceExplorer explorer;
    explorer.flying = true;
    explorer.altitudeMeters = 25.0;
    explorer.pitchRadians = -0.75;
    const auto advance = [&](SurfaceMotion motion) {
        advanceSurfaceExplorer(collision, explorer, motion, radiusMeters, 9.81, 100000.0, 0.5);
    };
    advance({.vertical = 1.0, .cruiseMetersPerSecond = 20.0});
    const bool climbsInPlace = std::abs(explorer.altitudeMeters - 35.0) < 1e-4 && explorer.chartMeters == glm::dvec2{};
    advance({.accelerated = true, .vertical = -1.0, .cruiseMetersPerSecond = 20.0});
    const bool descendsInPlace =
        std::abs(explorer.altitudeMeters - 25.0) < 1e-4 && explorer.chartMeters == glm::dvec2{};
    advance({.vertical = -1.0, .cruiseMetersPerSecond = maximumFlightMetersPerSecond});
    const bool stopsAtGround = explorer.altitudeMeters == 0.0;
    advance({.vertical = 1.0, .cruiseMetersPerSecond = maximumFlightMetersPerSecond});
    const bool verticalLimit = std::abs(explorer.altitudeMeters - 0.5 * maximumVerticalFlightMetersPerSecond) < 1e-4;
    explorer.pitchRadians = 0.0;
    advance({.forward = 1.0, .cruiseMetersPerSecond = 20.0});
    const bool usesCruiseSpeed = std::abs(glm::length(explorer.chartMeters) -
                                          10.0 * radiusMeters / (radiusMeters + explorer.altitudeMeters)) < 1e-4;

    ui::DiagnosticHud inspector;
    PlanetSurfaceInput controls{.lookCaptured = true};
    const auto handle = [&](const SDL_Event& event) {
        static_cast<void>(handlePlanetSurfaceInput(event, nullptr, inspector, explorer, controls));
    };
    SDL_Event event{};
    event.wheel = {.type = SDL_EVENT_MOUSE_WHEEL, .y = 2.0f};
    handle(event);
    const bool doubles = controls.cruiseMetersPerSecond == 2.0 * flightMetersPerSecond;
    event.wheel.direction = SDL_MOUSEWHEEL_FLIPPED;
    handle(event);
    const bool halves = controls.cruiseMetersPerSecond == flightMetersPerSecond;
    event.wheel.direction = SDL_MOUSEWHEEL_NORMAL;
    event.wheel.y = 100.0f;
    handle(event);
    const bool maximum = controls.cruiseMetersPerSecond == maximumFlightMetersPerSecond &&
                         computeSurfaceFlightSpeed(controls.cruiseMetersPerSecond, explorer.altitudeMeters, true) ==
                             maximumFlightMetersPerSecond;
    event.wheel.y = -100.0f;
    handle(event);
    const bool minimum = controls.cruiseMetersPerSecond == minimumFlightMetersPerSecond;
    explorer.flying = false;
    event.wheel.y = 2.0f;
    handle(event);
    const bool wheelOnlyInFlight = controls.cruiseMetersPerSecond == minimumFlightMetersPerSecond;
    event.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_LSHIFT, .mod = SDL_KMOD_LSHIFT};
    handle(event);
    event.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT};
    handle(event);
    const bool shiftedClick = controls.teleportRequested;
    controls.teleportRequested = false;
    event.key = {.type = SDL_EVENT_KEY_UP, .key = SDLK_LSHIFT, .mod = SDL_KMOD_NONE};
    handle(event);
    event.button = {.type = SDL_EVENT_MOUSE_BUTTON_DOWN, .button = SDL_BUTTON_LEFT};
    handle(event);
    const bool plainClickIgnored = !controls.teleportRequested;
    const bool gridStartsVisible = controls.showVoxelGrid;
    event.key = {.type = SDL_EVENT_KEY_DOWN, .key = SDLK_G};
    handle(event);
    const bool gridHidden = !controls.showVoxelGrid;
    event.key.repeat = true;
    handle(event);
    const bool ignoresGridRepeat = !controls.showVoxelGrid;
    event.key.repeat = false;
    handle(event);
    const bool gridToggle = gridStartsVisible && gridHidden && ignoresGridRepeat && controls.showVoxelGrid;

    constexpr double releaseAltitudeMeters = 20.0;
    constexpr double fallSeconds = 0.5;
    constexpr double gravity = simulation::gravity::standardGravityMetersPerSecondSquared;
    explorer.flying = true;
    explorer.altitudeMeters = releaseAltitudeMeters;
    event.key = {.type = SDL_EVENT_KEY_DOWN, .timestamp = 1'000'000'000, .key = SDLK_SPACE};
    handle(event);
    event.key.timestamp += 100'000'000;
    handle(event);
    const bool releasesAtAltitude =
        !explorer.flying && !controls.jump && explorer.altitudeMeters == releaseAltitudeMeters;
    advanceSurfaceExplorer(collision, explorer, readPlanetSurfaceMotion(controls), radiusMeters, gravity, 100000.0,
                           fallSeconds);
    const double expectedAltitudeMeters = releaseAltitudeMeters - 0.5 * gravity * fallSeconds * fallSeconds;
    const bool falls = std::abs(explorer.altitudeMeters - expectedAltitudeMeters) < 1e-4 &&
                       std::abs(explorer.radialVelocityMetersPerSecond + gravity * fallSeconds) < 1e-8;
    advanceSurfaceExplorer(collision, explorer, {}, radiusMeters, gravity, 100000.0, 3.0);
    const bool lands = explorer.altitudeMeters == 0.0 && explorer.radialVelocityMetersPerSecond == 0.0;
    const bool release = releasesAtAltitude && falls && lands;

    const bool flight = climbsInPlace && descendsInPlace && stopsAtGround && verticalLimit && usesCruiseSpeed;
    const bool wheel = doubles && halves && maximum && minimum && wheelOnlyInFlight;
    std::printf("[surface-flight] vertical/cruise=%d wheel/direction/limits=%d shift click=%d grid toggle=%d "
                "double-space fall=%d\n",
                flight, wheel, shiftedClick && plainClickIgnored, gridToggle, release);
    return flight && wheel && shiftedClick && plainClickIgnored && gridToggle && release;
}

bool verifySurfaceTeleport(render::device::GraphicsDevice& graphicsDevice,
                           render::world::PlanetSurfaceRenderer& renderer, SDL_GPUTexture* color, SDL_GPUTexture* depth,
                           glm::uvec2 sizePixels) {
    auto* const device = graphicsDevice.deviceHandle();
    SurfaceTeleport teleport;
    if (!teleport.initialize(graphicsDevice)) {
        return false;
    }
    auto explorer = placeSurfaceExplorer(glm::normalize(glm::dvec3(2.0, 1.0, -1.0)));
    explorer.flying = true;
    explorer.altitudeMeters = 24.0;
    explorer.yawRadians = 0.83;
    explorer.pitchRadians = -0.55;
    SurfaceChunkStream stream{};
    updateSurfaceChunkStream(stream, explorer.chartMeters);
    const float aspectRatio = static_cast<float>(sizePixels.x) / sizePixels.y;
    const auto rememberFrame = [&](std::uint64_t reliefRevision = 11U) {
        render::world::SurfaceDepthProjection projection;
        auto* commands = SDL_AcquireGPUCommandBuffer(device);
        if (!commands) {
            return false;
        }
        if (!renderer.draw(commands, color, depth, explorer, stream, radiusMeters, 2300.0f, aspectRatio,
                           buildPreviewSpaceSkyLayout(), nullptr, &projection)) {
            SDL_CancelGPUCommandBuffer(commands);
            return false;
        }
        if (!SDL_SubmitGPUCommandBuffer(commands)) {
            return false;
        }
        teleport.rememberPresentedDepth(depth, sizePixels, projection, explorer, radiusMeters, 7U, reliefRevision);
        return true;
    };

    const auto view = readSurfaceExplorerView(explorer, radiusMeters);
    const auto eyeFromCenter = view.eyeMeters + glm::dvec3(0.0, radiusMeters, 0.0);
    const double tangentHalfFieldOfView = std::tan(31.0 * std::numbers::pi / 180.0);
    const auto centerPixelOffset = glm::dvec2(1U - sizePixels.x % 2U, 1U - sizePixels.y % 2U) / glm::dvec2(sizePixels);
    const auto ray =
        glm::normalize(view.look + view.right * (centerPixelOffset.x * aspectRatio * tangentHalfFieldOfView) -
                       glm::cross(view.right, view.look) * (centerPixelOffset.y * tangentHalfFieldOfView));
    const double alongRay = glm::dot(eyeFromCenter, ray);
    const double distance =
        -alongRay -
        std::sqrt(alongRay * alongRay - (glm::dot(eyeFromCenter, eyeFromCenter) - radiusMeters * radiusMeters));
    const auto expectedDirection = glm::normalize(surfaceDirectionToWorld(explorer, eyeFromCenter + distance * ray));

    ui::DiagnosticHud snapshotInspector;
    engine::surfaceExplorer::SurfacePlayerCollision snapshotCollision;
    PlanetSurfaceSessionState snapshotSession{};
    snapshotSession.inspector = &snapshotInspector;
    snapshotSession.teleport = &teleport;
    snapshotSession.collision = &snapshotCollision;
    snapshotSession.navigation.globeSubdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel;
    const auto coarsePlanetState = simulation::secularThermal::initializeSecularThermalPlanet(
        {.subdivisionLevel = simulation::sphere::coarsePostImpactSubdivisionLevel});
    publishPlanetCoolingSnapshot(snapshotSession, coarsePlanetState, true);
    const std::uint64_t stableReliefRevision = snapshotSession.terrain.revision;

    if (!rememberFrame(stableReliefRevision)) {
        return false;
    }
    explorer.pitchRadians = -0.2;
    teleport.request();
    publishPlanetCoolingSnapshot(snapshotSession, coarsePlanetState, true); // Unchanged relief keeps teleport alive.
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    teleport.applyCompleted(explorer, radiusMeters, 7U, snapshotSession.terrain.revision);
    const bool reachedGround =
        snapshotSession.terrain.revision == stableReliefRevision && explorer.flying && explorer.altitudeMeters == 0.0 &&
        explorer.pitchRadians == -0.2 &&
        glm::distance(expectedDirection, surfaceExplorerDirection(explorer, radiusMeters)) * radiusMeters < 0.005;

    // Stale snapshot revision / world run must discard an in-flight teleport pick instead of landing on old relief.
    explorer.pitchRadians = -0.55;
    explorer.altitudeMeters = 24.0;
    const auto beforeStaleRevision = explorer.chartMeters;
    if (!rememberFrame()) {
        return false;
    }
    teleport.request();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    teleport.applyCompleted(explorer, radiusMeters, 7U, 12U);
    const bool staleRevisionIgnored = explorer.chartMeters == beforeStaleRevision && explorer.altitudeMeters == 24.0;

    explorer.pitchRadians = 0.5;
    explorer.altitudeMeters = 12.0;
    const auto beforeSky = explorer.chartMeters;
    if (!rememberFrame()) {
        return false;
    }
    teleport.request();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    teleport.applyCompleted(explorer, radiusMeters, 7U, 11U);
    const bool skyIgnored = explorer.chartMeters == beforeSky && explorer.altitudeMeters == 12.0;

    explorer.pitchRadians = -0.7;
    if (!rememberFrame()) {
        return false;
    }
    teleport.request();
    teleport.cancel();
    if (!SDL_WaitForGPUIdle(device)) {
        return false;
    }
    teleport.applyCompleted(explorer, radiusMeters, 7U, 11U);
    const bool cancelled = explorer.chartMeters == beforeSky && explorer.altitudeMeters == 12.0;
    std::printf("[surface-teleport] last presented center=%d stale snapshot ignored=%d sky ignored=%d cancelled=%d\n",
                reachedGround, staleRevisionIgnored, skyIgnored, cancelled);
    return reachedGround && staleRevisionIgnored && skyIgnored && cancelled;
}

} // namespace derivean::application::test
