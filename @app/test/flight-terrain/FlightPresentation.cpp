#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>
#include <cstdio>
#include <numbers>
#include <utility>

namespace derivean::application::test::flightTerrain {
namespace {
// Substitute only the acquisition. SDL still records and submits the actual nearest-neighbour blit.
thread_local SDL_GPUTexture* drawableTexture = nullptr;

bool SDLCALL acquireDrawable(SDL_GPUCommandBuffer*, SDL_Window*, SDL_GPUTexture** texture, Uint32* width,
                             Uint32* height) {
    *texture = std::exchange(drawableTexture, nullptr);
    *width = 2880;
    *height = 1800;
    return true;
}

void awaitFlight(const char* stage, auto condition) {
    const auto deadline = SDL_GetTicks() + 30000;
    while (!condition()) {
        require(SDL_GetTicks() < deadline, stage);
        SDL_Delay(1);
    }
}
} // namespace

void checkFlightPresentation(GraphicsDevice&) {
    // The test runner's hidden window has an independent 640 x 360 drawable.
    GraphicsDevice graphics;
    require(graphics.initialize(nullptr), "offscreen flight presentation device");
    DesktopScene scene;
    auto& planet = scene.planet;
    ui::DiagnosticHud desktop;
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "flight presentation interface");
    desktop.bindPlanet(planet);
    planet.start({42, 0, 16, 0}).value();
    awaitFlight("missing paused sample before resize", [&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot;
    });
    PresentedFrame initial;
    const auto draw = [&](PresentedFrame& frame) {
        return drawDesktop(graphics, desktop, &frame, &scene);
    };
    require(draw(initial) == DesktopFrameResult::Complete, "missing initial globe");
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    const auto settle = [&](unsigned width) {
        awaitFlight("missing complete native flight after resize", [&] {
            const auto local = planet.prepare().value()->localTerrain;
            require(local && local->error.empty(), local ? local->error : "missing flight during resize");
            return local->phase == LocalTerrainPhase::ready && local->flight &&
                   local->flight->viewport.widthPixels == width;
        });
    };
    settle(1440);
    require(draw(initial) == DesktopFrameResult::Complete && initial.identity(), "missing initial native image");
    const auto original = initial.identity()->planet;
    const auto number = planet.presentedFrameNumber();
    PresentedFrame capture(acquireDrawable);
    require(draw(capture) == DesktopFrameResult::Retry && planet.presented() == original.get() &&
                planet.presentedFrameNumber() == number && planet.pickPixel(720.5, 426.5),
            "an unavailable drawable invalidated the last complete projection");
    require(draw(initial) == DesktopFrameResult::Complete && initial.identity(), "missing image after a valid pick");
    const auto reference = initial.download();
    const auto published = initial.identity()->planet;
    const auto& view = *published->localTerrain->flight;
    require(view.viewport.topPixels == 64 && published->pixelDensity == 1, "wrong initial pixel mapping");
    const auto shown = checked(engine::camera::pixelRay(view, 360, 149));
    const auto stale = checked(engine::camera::pixelRay(view, 720, 362));
    const double degrees =
        std::acos(world::computeDotProduct(shown.direction, stale.direction)) * 180 / std::numbers::pi;
    PresentedFrame destination;
    const auto acquire = [&] {
        drawableTexture = destination.prepare(graphics.deviceHandle(), graphics.swapchainFormat(), 2880, 1800);
        require(drawableTexture, "resized drawable allocation failed");
        return draw(capture);
    };
    require(acquire() == DesktopFrameResult::Retry && !drawableTexture, "resize race did not retry");
    destination.publish({});
    const auto stretched = destination.download();
    require(reference && stretched && pixel(stretched, 720, 426) == pixel(reference, 360, 213),
            "the submitted drawable did not contain the stretched flight image");
    const auto accepted = planet.pickPixel(720.5, 426.5);
    std::printf("[flight-terrain] 1440x900 -> 2880x1800 | (720,426) maps to (360,149) vs (720,362), %.6f degrees, "
                "pick accepted %d\n",
                degrees, accepted.has_value());
    require(!accepted && !planet.presented() && !planet.presentedFrameNumber() && !capture.identity() &&
                !capture.download() && planet.needsRedraw() && planet.read().snapshot == published->status.snapshot,
            "a stretched presentation left the old camera available for picking");
    desktop.resizeViewport(2880, 1800, 1);
    planet.resizeViewport(2880, 1800, 1);
    settle(2880);
    require(acquire() == DesktopFrameResult::Complete && capture.identity() &&
                capture.identity()->planet.get() == planet.presented() &&
                planet.presentedFrameNumber() == capture.identity()->frameNumber &&
                capture.identity()->frameNumber == initial.identity()->frameNumber.value() + 1 &&
                planet.presented()->viewport.w == 2880 && planet.pickPixel(1440.5, 876.5),
            "a complete matching drawable did not restore the submitted camera");
    std::puts("[flight-terrain] unavailable drawable retained pick, complete 2880x1800 restored pick");
}
} // namespace derivean::application::test::flightTerrain
