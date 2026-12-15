#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <atomic>
#include <utility>

namespace derivean::application::test::flightTerrain {
using engine::test::waitUntil;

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

void startDesktop(GraphicsDevice& graphics, ui::DiagnosticHud& desktop, PlanetControl& planet, std::uint64_t steps) {
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "offscreen flight interface");
    desktop.bindPlanet(planet);
    planet.start({42, 0, steps, 0}).value();
    waitUntil("missing paused globe", [&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot;
    });
}
} // namespace

void checkFlightPresentation(GraphicsDevice&) {
    // The test runner's hidden window has an independent 640 x 360 drawable.
    GraphicsDevice graphics;
    require(graphics.initialize(nullptr), "offscreen flight presentation device");
    DesktopScene scene;
    auto& planet = scene.planet;
    ui::DiagnosticHud desktop;
    startDesktop(graphics, desktop, planet, 16);
    PresentedFrame initial;
    const auto draw = [&](PresentedFrame& frame) {
        return drawDesktop(graphics, desktop, &frame, &scene);
    };
    require(draw(initial) == DesktopFrameResult::Complete, "missing initial globe");
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    const auto settle = [&](unsigned width) {
        waitUntil("missing complete native flight after resize", [&] {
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
    require(shown.direction != stale.direction, "stretched and stale picks must distinguish two rays");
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
}

void checkFlightRecovery(GraphicsDevice& graphics) {
    std::atomic<unsigned> attempts{};
    std::atomic<bool> failing = true;
    std::atomic<bool> repeatedRegion = false;
    const auto prepareFrame = [&](const auto&... inputs) -> decltype(render::prepareFlightTerrain(inputs...)) {
        ++attempts;
        if (failing) {
            return std::unexpected("controlled initial appearance failure");
        }
        auto result = render::prepareFlightTerrain(inputs...);
        if (result && repeatedRegion && !(*result)->regions.empty()) {
            auto invalid = std::make_shared<render::FlightTerrain>(**result);
            invalid->regions.push_back(invalid->regions.front());
            return invalid;
        }
        return result;
    };
    DesktopScene scene{.planet = PlanetControl(prepareFrame)};
    auto& planet = scene.planet;
    ui::DiagnosticHud desktop;
    startDesktop(graphics, desktop, planet, 14'415'511'680'000'000);
    PresentedFrame capture;
    const auto draw = [&] {
        require(drawDesktop(graphics, desktop, &capture, &scene) == DesktopFrameResult::Complete &&
                    capture.identity() && capture.identity()->planet == scene.prepared &&
                    scene.prepared.get() == planet.presented() && capture.download(),
                "a terminal flight status failed to reach the submitted desktop");
    };
    draw();
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    // Isolate an exterior-only request. No native page arrives later to trigger a fresh attempt.
    planet.moveFlight({.speedDoublings = 14, .outward = 1, .elapsedSeconds = 1}).value();
    waitUntil("both initial appearance failures", [&] {
        planet.pumpLocalTerrain();
        const auto local = planet.localTerrain();
        return attempts >= 2 && local && local->phase == LocalTerrainPhase::failed;
    });
    for (unsigned tick = 0; tick < 50; ++tick) {
        planet.pumpLocalTerrain();
        SDL_Delay(1);
    }
    draw();
    const auto failed = scene.prepared->localTerrain;
    require(failed && failed->phase == LocalTerrainPhase::failed && !failed->flightTerrain &&
                failed->error == "controlled initial appearance failure" && failed->flight,
            "the first flight error was replaced by pending data or synthetic terrain");
    failing = false;
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    waitUntil("first successful appearance", [&] {
        planet.pumpLocalTerrain();
        const auto local = planet.localTerrain();
        return local && local->phase == LocalTerrainPhase::ready && local->flightTerrain;
    });
    draw();
    const auto recovered = scene.prepared->localTerrain;
    require(recovered && recovered->flight && recovered->flightTerrain && recovered->error.empty() &&
                recovered->flightTerrain->revision ==
                    engine::planetRun::describeRevision(*scene.prepared->status.snapshot),
            "the next flight request did not submit the confirmed sample");
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.125}).value();
    waitUntil("outward motion", [&] {
        planet.pumpLocalTerrain();
        const auto local = planet.localTerrain();
        return local && local->phase == LocalTerrainPhase::ready && local->flight && local->flightTerrain &&
               local->flight->eyeMeters != recovered->flight->eyeMeters && local->snapshot == recovered->snapshot;
    });
    draw();
    const auto previous = capture.download();
    const auto published = capture.identity()->planet;
    const auto number = capture.identity()->frameNumber;
    // A small motion can reuse every immutable region and bypass the builder.
    // Two explicit commits give the rejected and accepted images distinct physical identities.
    const auto advance = [&](std::uint64_t step) {
        const auto boundary = engine::planetRun::describeRevision(*planet.read().snapshot);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        waitUntil("missing committed flight step", [&] {
            const auto status = planet.read();
            require(status.phase != engine::planetRun::Phase::failed, status.error);
            planet.pumpLocalTerrain();
            const auto local = planet.localTerrain();
            return status.phase == engine::planetRun::Phase::paused && status.snapshot &&
                   status.snapshot->sample->time.step == step && local && local->phase == LocalTerrainPhase::ready &&
                   local->snapshot == status.snapshot && local->flightTerrain;
        });
    };
    repeatedRegion = true;
    advance(1);
    require(drawDesktop(graphics, desktop, &capture, &scene) == DesktopFrameResult::Retry && capture.identity() &&
                capture.identity()->planet == published && capture.identity()->frameNumber == number &&
                planet.presented() == published.get(),
            "invalid publication replaced the submitted image or its pick");
    requireSameImage(previous, capture.download());
    repeatedRegion = false;
    advance(2);
    draw();
    require(capture.identity()->planet != published &&
                capture.identity()->planet->status.snapshot == planet.read().snapshot,
            "recovery did not publish the new frame");
}
} // namespace derivean::application::test::flightTerrain
