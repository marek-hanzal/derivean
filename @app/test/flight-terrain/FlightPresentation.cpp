#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <atomic>
#include <mutex>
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

void submit(GraphicsDevice& graphics, ui::DiagnosticHud& desktop, DesktopScene& scene, PresentedFrame& frame) {
    require(drawDesktop(graphics, desktop, &frame, &scene) == DesktopFrameResult::Complete && frame.identity() &&
                frame.identity()->planet == scene.prepared && scene.prepared &&
                scene.prepared.get() == scene.planet.presented(),
            "the submitted image and planet disagree");
}

void startDesktop(GraphicsDevice& graphics, ui::DiagnosticHud& desktop, DesktopScene& scene, PresentedFrame& frame,
                  std::uint64_t steps) {
    auto& planet = scene.planet;
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "offscreen flight interface");
    desktop.bindPlanet(planet);
    planet.start({42, 0, steps, 0}).value();
    waitUntil("missing paused globe", [&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot;
    });
    submit(graphics, desktop, scene, frame);
    planet.pick(0.5, 0.5).value();
}
} // namespace

void checkFlightPresentation(GraphicsDevice&) {
    // The test runner's hidden window has an independent 640 x 360 drawable.
    GraphicsDevice graphics;
    require(graphics.initialize(nullptr), "offscreen flight presentation device");
    DesktopScene scene;
    ui::DiagnosticHud desktop;
    PresentedFrame initial;
    auto& planet = scene.planet;
    startDesktop(graphics, desktop, scene, initial, 16);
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
    submit(graphics, desktop, scene, initial);
    const auto original = initial.identity()->planet;
    const auto number = planet.presentedFrameNumber();
    PresentedFrame capture(acquireDrawable);
    const auto draw = [&] {
        return drawDesktop(graphics, desktop, &capture, &scene);
    };
    require(draw() == DesktopFrameResult::Retry && planet.presented() == original.get() &&
                planet.presentedFrameNumber() == number && planet.pickPixel(720.5, 450.5),
            "an unavailable drawable invalidated the last complete projection");
    submit(graphics, desktop, scene, initial);
    const auto reference = initial.download();
    const auto published = initial.identity()->planet;
    const auto& view = *published->localTerrain->flight;
    require(view.viewport == engine::camera::FlightViewport{0, 0, 1440, 900} && published->pixelDensity == 1,
            "wrong initial pixel mapping");
    const auto shown = checked(engine::camera::pixelRay(view, 360, 225));
    const auto stale = checked(engine::camera::pixelRay(view, 720, 450));
    require(shown.direction != stale.direction, "stretched and stale picks must distinguish two rays");
    PresentedFrame destination;
    const auto acquire = [&] {
        drawableTexture = destination.prepare(graphics.deviceHandle(), graphics.swapchainFormat(), 2880, 1800);
        require(drawableTexture, "resized drawable allocation failed");
        return draw();
    };
    require(acquire() == DesktopFrameResult::Retry && !drawableTexture, "resize race did not retry");
    destination.publish({});
    const auto stretched = destination.download();
    require(reference && stretched && pixel(stretched, 720, 450) == pixel(reference, 360, 225),
            "the submitted drawable did not contain the stretched flight image");
    const auto accepted = planet.pickPixel(720.5, 450.5);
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
                planet.presented()->localTerrain->flight->viewport ==
                    engine::camera::FlightViewport{0, 0, 2880, 1800} &&
                planet.pickPixel(1440.5, 900.5),
            "a complete matching drawable did not restore the submitted camera");
}

void checkFlightRecovery(GraphicsDevice& graphics) {
    std::mutex firstBuild;
    std::atomic<unsigned> attempts{};
    std::atomic<bool> failing = true;
    std::atomic<bool> repeatedRegion = false;
    const auto prepareFrame = [&](const auto&... inputs) -> decltype(render::prepareFlightTerrain(inputs...)) {
        const std::lock_guard building(firstBuild);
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
    ui::DiagnosticHud desktop;
    PresentedFrame capture;
    auto& planet = scene.planet;
    startDesktop(graphics, desktop, scene, capture, 14'415'511'680'000'000);
    require(capture.download() != nullptr, "missing initial globe");
    const auto draw = [&] {
        submit(graphics, desktop, scene, capture);
        auto image = capture.download();
        require(image != nullptr, "missing submitted flight image");
        return image;
    };
    std::unique_lock blocked(firstBuild);
    planet.enterFlight().value();
    // Isolate an exterior-only request. No native page arrives later to trigger a fresh attempt.
    planet.moveFlight({.speedDoublings = 14, .outward = 1, .elapsedSeconds = 1}).value();
    draw();
    blocked.unlock();
    const auto& pending = scene.prepared->localTerrain;
    const auto area = scene.prepared->viewport;
    require(pending && pending->flight && !pending->flightTerrain && pending->phase == LocalTerrainPhase::pending &&
                !planet.pickPixel(area.x + area.w / 2 + 0.5, area.y + area.h / 2 + 0.5),
            "first flight view must present without a terrain pick while the worker is pending");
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
    const auto previous = draw();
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
