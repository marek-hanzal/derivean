#include "desktop/fn/DrawDesktop.hpp"

#include "desktop/schema/DesktopScene.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/PreparePlanetSurface.hpp"
#include "voxel-render/fn/DrawFlightTerrain.hpp"
#include "voxel-render/fn/DrawVoxelTerrain.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include <chrono>
#include <utility>

namespace derivean::application {
namespace {

bool prepareScene(DesktopScene& scene, ui::DiagnosticHud& desktop) {
    const auto density = desktop.displayDensityScale();
    // Changing views can discard the prepared scene without replacing the run displayed by the HUD.
    const bool guide = desktop.helpVisible() && desktop.helpVisible(scene.planet.read().runIdentity);
    scene.planet.resizeViewport(desktop.widthPixels(), desktop.heightPixels(), density, guide);
    auto candidate = scene.planet.prepare();
    if (!candidate) {
        return SDL_SetError("Could not project planet: %s", candidate.error().c_str());
    }
    if (*candidate == scene.prepared) {
        return true;
    }
    const auto& frame = **candidate;
    auto surface = preparePlanetSurface(frame, density, scene.cache);
    if (!surface) {
        return SDL_SetError("Could not prepare planet: %s", surface.error().c_str());
    }
    scene.surface = std::move(*surface);
    scene.prepared = std::move(*candidate);
    desktop.updatePlanet(frame);
    return true;
}

bool drawPlanet(render::device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen,
                std::uint32_t width, std::uint32_t height, const DesktopScene& scene) {
    if (scene.surface && !render::drawGlobe(graphics, commands, screen, width, height, *scene.surface)) {
        return false;
    }
    const auto& frame = *scene.prepared;
    const auto& local = frame.localTerrain;
    if (!local || (!local->flight && !local->appearance)) {
        return true;
    }
    if (local->flight) {
        const auto& view = *local->flight;
        const auto& viewport = view.viewport;
        const auto& terrain = local->flightTerrain;
        // A terminal first-build failure has only the HUD to present. If an earlier
        // complete image survived, draw and publish it with its own view and snapshot.
        if (!terrain && local->phase == LocalTerrainPhase::failed) {
            return true;
        }
        if (!terrain || !local->snapshot || local->snapshot != frame.status.snapshot || local->projection ||
            view.revision != engine::planetRun::describeRevision(*local->snapshot) ||
            view.revision != terrain->revision || terrain->native != local->appearance ||
            static_cast<bool>(local->terrain) != static_cast<bool>(terrain->native) ||
            (local->terrain && view.revision != local->terrain->source.revision) ||
            !std::cmp_equal(viewport.leftPixels, frame.viewport.x) ||
            !std::cmp_equal(viewport.topPixels, frame.viewport.y) ||
            !std::cmp_equal(viewport.widthPixels, frame.viewport.w) ||
            !std::cmp_equal(viewport.heightPixels, frame.viewport.h)) {
            return SDL_SetError("Flight geometry, sample and viewport must belong to one image.");
        }
        return render::recordFlightDraw(graphics, commands, screen, width, height, view, *terrain, local->lighting);
    }
    return local->projection && render::drawVoxelTerrain(graphics, commands, screen, width, height, frame.viewport,
                                                         local->appearance, *local->projection, local->lighting);
}

bool clearTarget(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen) {
    SDL_GPUColorTargetInfo target{};
    target.texture = screen;
    target.clear_color = {0.047f, 0.063f, 0.082f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands, &target, 1, nullptr);
    if (!pass) {
        return false;
    }
    SDL_EndGPURenderPass(pass);
    return true;
}

DesktopFrameResult presentWindow(SDL_Window* window, SDL_GPUCommandBuffer* commands, const PresentedFrame& frame,
                                 std::uint32_t width, std::uint32_t height) {
    SDL_GPUTexture* swapchain = nullptr;
    std::uint32_t acquiredWidth = 0;
    std::uint32_t acquiredHeight = 0;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &swapchain, &acquiredWidth, &acquiredHeight)) {
        return DesktopFrameResult::Failed;
    }
    if (!swapchain) {
        return DesktopFrameResult::Retry;
    }
    // An acquired image must be submitted. Cover it even if the window changed size during recording.
    frame.present(commands, swapchain, acquiredWidth, acquiredHeight);
    return width == acquiredWidth && height == acquiredHeight ? DesktopFrameResult::Complete
                                                              : DesktopFrameResult::Retry;
}

} // namespace

DesktopFrameResult drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                               PresentedFrame* capture, DesktopScene* scene) {
    const auto frameStarted = std::chrono::steady_clock::now();
    auto* window = graphicsDevice.windowHandle();
    if (window) {
        const auto viewport = input::readDesktopViewport(window);
        if (!viewport) {
            return DesktopFrameResult::Retry;
        }
        desktop.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                               input::computeWindowPixelDensity(*viewport));
    }
    if (scene && !prepareScene(*scene, desktop)) {
        return DesktopFrameResult::Failed;
    }
    if (scene) {
        const auto& local = scene->prepared->localTerrain;
        if (!local || (!local->appearance && !local->flightTerrain)) {
            graphicsDevice.voxelTerrainResources().clear();
        }
        // Keep the last complete presentation while awaiting the first exterior. Jolt detail is optional.
        if (local && local->flight && !local->flightTerrain && local->phase != LocalTerrainPhase::failed &&
            !desktop.setupVisible()) {
            return DesktopFrameResult::Retry;
        }
    }

    // Only attach the swapchain after both the planet and the interface have recorded successfully.
    PresentedFrame temporary;
    auto& frame = capture ? *capture : temporary;
    const auto width = desktop.widthPixels();
    const auto height = desktop.heightPixels();
    auto* device = graphicsDevice.deviceHandle();
    // A resize can retire the entire prior depth set. Do this before recording commands
    // and before invalidating the last submitted capture and its corresponding pick.
    const bool visible = !desktop.setupVisible();
    if (visible && scene) {
        const auto& local = scene->prepared->localTerrain;
        if (local && local->flight && local->flightTerrain &&
            !render::prepareFlightDraw(graphicsDevice, width, height, *local->flight, *local->flightTerrain)) {
            return DesktopFrameResult::Retry;
        }
    }
    auto* screen = frame.prepare(device, graphicsDevice.swapchainFormat(), width, height);
    if (!screen) {
        return DesktopFrameResult::Retry;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return DesktopFrameResult::Failed;
    }
    if (!clearTarget(commands, screen)) {
        SDL_CancelGPUCommandBuffer(commands);
        return DesktopFrameResult::Failed;
    }
    const bool planetDrawn = !visible || !scene || drawPlanet(graphicsDevice, commands, screen, width, height, *scene);
    const bool drawn = planetDrawn && desktop.renderOverlay(commands, screen);
    auto outcome = drawn ? DesktopFrameResult::Complete : DesktopFrameResult::Retry;
    if (drawn && window) {
        outcome = presentWindow(window, commands, frame, width, height);
    }
    // A command buffer with a swapchain attachment must be submitted even on a resize race.
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    const auto frameSubmitted = std::chrono::steady_clock::now();
    desktop.finishFrameSubmission(submitted);
    if (!submitted) {
        return DesktopFrameResult::Failed;
    }
    if (outcome == DesktopFrameResult::Complete) {
        FrameIdentity identity{desktop.inspectorVisible()};
        if (scene) {
            identity.frameNumber = scene->planet.publish(scene->prepared, visible);
            if (visible && identity.frameNumber) {
                identity.planet = scene->prepared;
                if (scene->prepared->localTerrain) {
                    identity.viewport = scene->prepared->viewport;
                    identity.frameMilliseconds =
                        std::chrono::duration<double, std::milli>(frameSubmitted - frameStarted).count();
                } else if (scene->surface) {
                    identity.viewport = scene->surface->viewport;
                }
            }
        }
        const bool flightVisible = identity.planet && identity.planet->localTerrain &&
                                   identity.planet->localTerrain->flight &&
                                   identity.planet->localTerrain->flightTerrain;
        frame.publish(std::move(identity));
        graphicsDevice.voxelTerrainResources().flight().publishCoverage(flightVisible);
    }
    return outcome;
}

} // namespace derivean::application
