#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <atomic>
#include <cstdio>

namespace derivean::application::test::flightTerrain {
void checkFlightRecovery(GraphicsDevice& graphics) {
    std::atomic<unsigned> attempts{};
    std::atomic<bool> failing = true;
    std::atomic<bool> repeatedRegion = false;
    const auto prepareFrame = [&](const auto&... inputs) -> decltype(render::prepareFlightTerrain(inputs...)) {
        if (failing) {
            ++attempts;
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
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "offscreen flight recovery interface");
    desktop.bindPlanet(planet);
    PresentedFrame capture;
    const auto draw = [&] {
        require(drawDesktop(graphics, desktop, &capture, &scene) == DesktopFrameResult::Complete &&
                    capture.identity() && capture.identity()->planet == scene.prepared &&
                    scene.prepared.get() == planet.presented() && capture.download(),
                "a terminal flight status failed to reach the submitted desktop");
    };
    const auto await = [&](auto ready) {
        const auto limit = SDL_GetTicks() + 30000;
        while (!ready()) {
            require(SDL_GetTicks() < limit, "initial flight recovery timed out");
            SDL_Delay(1);
        }
    };
    planet.start({42, 0, 8, 0}).value();
    await([&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot;
    });
    draw();
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    // Isolate an exterior-only request. No native page arrives later to trigger a fresh attempt.
    planet.moveFlight({.speedDoublings = 14, .outward = 1, .elapsedSeconds = 1}).value();
    await([&] {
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
    const auto retries = attempts.load();
    failing = false;
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.0625}).value();
    await([&] {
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
    const auto previous = capture.download();
    const auto published = capture.identity()->planet;
    const auto number = capture.identity()->frameNumber;
    // A small motion can reuse every immutable region and bypass the builder.
    // Two explicit commits give the rejected and accepted images distinct physical identities.
    const auto advance = [&](std::uint64_t step) {
        const auto boundary = engine::planetRun::describeRevision(*planet.read().snapshot);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        await([&] {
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
    std::printf("[flight-terrain] initial failure | %u attempts, failed HUD after 50 pumps, next request ready, step 1 "
                "rejected intact, step 2 submitted\n",
                retries);
}
} // namespace derivean::application::test::flightTerrain
