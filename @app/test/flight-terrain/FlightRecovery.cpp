#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "flight-terrain/FlightControls.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <atomic>
#include <cstdio>
#include <format>

namespace derivean::application::test::flightTerrain {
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
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "offscreen flight recovery interface");
    desktop.bindPlanet(planet);
    PresentedFrame capture;
    const auto draw = [&] {
        require(drawDesktop(graphics, desktop, &capture, &scene) == DesktopFrameResult::Complete &&
                    capture.identity() && capture.identity()->planet == scene.prepared &&
                    scene.prepared.get() == planet.presented() && capture.download(),
                "a terminal flight status failed to reach the submitted desktop");
    };
    const auto await = [&](std::string_view stage, auto ready) {
        const auto limit = SDL_GetTicks() + 30000;
        bool complete = false;
        while (!(complete = ready()) && SDL_GetTicks() < limit) {
            SDL_Delay(1);
        }
        const auto local = planet.localTerrain();
        const auto revision = [](const auto& snapshot) {
            return snapshot ? engine::planetRun::describeRevision(*snapshot).revision : 0;
        };
        const auto confirmed = capture.identity() ? capture.identity()->planet : nullptr;
        const auto diagnostic =
            std::format("[flight-terrain] recovery {} | request {} ready {} submitted {} frame {} phase {} attempts {}",
                        stage, local ? local->requestedRevision : 0, local ? revision(local->snapshot) : 0,
                        confirmed ? revision(confirmed->status.snapshot) : 0, planet.presentedFrameNumber().value_or(0),
                        local ? static_cast<int>(local->phase) : -1, attempts.load());
        require(complete, diagnostic + " timed out");
        std::puts(diagnostic.c_str());
    };
    planet.start({42, 0, 14'415'511'680'000'000, 0}).value();
    await("planet startup", [&] {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        return status.phase == engine::planetRun::Phase::paused && status.snapshot;
    });
    draw();
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    // Isolate an exterior-only request. No native page arrives later to trigger a fresh attempt.
    planet.moveFlight({.speedDoublings = 14, .outward = 1, .elapsedSeconds = 1}).value();
    await("both initial appearance failures", [&] {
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
    await("first successful appearance", [&] {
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
    const auto beforeMotion = attempts.load();
    planet.moveFlight({.outward = 1, .elapsedSeconds = 0.125}).value();
    await("outward motion", [&] {
        planet.pumpLocalTerrain();
        const auto local = planet.localTerrain();
        return local && local->phase == LocalTerrainPhase::ready && local->flight && local->flightTerrain &&
               local->flight->eyeMeters != recovered->flight->eyeMeters && local->snapshot == recovered->snapshot;
    });
    draw();
    std::printf("[flight-terrain] recovery motion | same geometry %d additional builds %u\n",
                scene.prepared->localTerrain->flightTerrain == recovered->flightTerrain,
                attempts.load() - beforeMotion);
    const auto previous = capture.download();
    const auto published = capture.identity()->planet;
    const auto number = capture.identity()->frameNumber;
    // A small motion can reuse every immutable region and bypass the builder.
    // Two explicit commits give the rejected and accepted images distinct physical identities.
    const auto advance = [&](std::uint64_t step) {
        const auto boundary = engine::planetRun::describeRevision(*planet.read().snapshot);
        planet.advance(1, boundary.runIdentity, boundary.revision).value();
        await(std::format("step {}", step), [&] {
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
