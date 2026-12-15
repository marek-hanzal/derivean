#include "terrain-stream/CheckFlightSubmission.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "terrain-stream/CheckFlightLight.hpp"
#include "terrain-stream/CheckSurfaceTransfers.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include "voxel-stream/fn/Source.hpp"
#include <cstdio>
#include <format>

namespace derivean::application::test {
namespace {
using engine::test::require;
using Snapshot = LocalTerrainControl::Snapshot;

Snapshot committed(const PlanetControl& planet, std::uint64_t step) {
    // Observe the physical commit without pumping the desktop. Its first draw must still retain the previous image.
    const auto deadline = SDL_GetTicks() + 30000;
    do {
        const auto status = planet.read();
        require(status.phase != engine::planetRun::Phase::failed, status.error);
        if (status.phase == engine::planetRun::Phase::paused && status.snapshot &&
            status.snapshot->sample->time.step == step) {
            return status.snapshot;
        }
        SDL_Delay(1);
    } while (SDL_GetTicks() < deadline);
    throw std::runtime_error("physical flight boundary did not arrive");
}

void awaitTerrain(PlanetControl& planet, const Snapshot& snapshot) {
    const auto deadline = SDL_GetTicks() + 30000;
    do {
        planet.pumpLocalTerrain();
        const auto frame = planet.localTerrain();
        require(frame && frame->error.empty(), frame ? frame->error : "missing local terrain");
        if (frame->phase == LocalTerrainPhase::ready && frame->snapshot == snapshot) {
            return;
        }
        SDL_Delay(1);
    } while (SDL_GetTicks() < deadline);
    throw std::runtime_error("flight appearance did not settle");
}

LocalTerrainControl::Frame checkedFrame(const PresentedFrame& capture, const Snapshot& expected,
                                        std::uint64_t requested, LocalTerrainPhase phase) {
    const auto& identity = *capture.identity();
    const auto& submitted = *identity.planet;
    const auto& local = submitted.localTerrain;
    const auto revision = engine::planetRun::describeRevision(*expected);
    require(submitted.status.snapshot == expected && submitted.status.runIdentity == expected->runIdentity && local &&
                local->snapshot == expected && local->phase == phase && local->requestedRevision == requested &&
                local->flight && local->flight->revision == revision && local->flightTerrain &&
                local->flightTerrain->revision == revision && local->flightTerrain->native == local->appearance &&
                (!local->terrain || local->terrain->source == *engine::voxelStream::sourceFrom(expected)),
            "the submitted flight image mixed physical boundaries");
    checkFlightLight(*local);
    return local;
}

std::vector<std::uint8_t> centerPatch(const PresentedFrame& capture) {
    const auto image = capture.download();
    const auto area = capture.identity()->viewport;
    require(image && image->format == SDL_PIXELFORMAT_RGB24 && area.w >= 32 && area.h >= 32,
            "missing flight image or invalid drawable area");
    std::vector<std::uint8_t> result;
    for (int offset = -16; offset < 16; ++offset) {
        const auto* row =
            static_cast<const std::uint8_t*>(image->pixels) + (area.y + area.h / 2 + offset) * image->pitch;
        const auto* first = row + (area.x + area.w / 2 - 16) * 3;
        result.insert(result.end(), first, first + 32 * 3);
    }
    return result;
}
} // namespace

void checkFlightSubmission() {
    render::device::GraphicsDevice graphics;
    require(graphics.initialize(nullptr), "offscreen flight device");
    checkSurfaceTransfers(graphics);
    DesktopScene scene;
    ui::DiagnosticHud desktop;
    require(desktop.initialize(graphics, 1440, 900, 1, false, true), "offscreen flight interface");
    auto& planet = scene.planet;
    desktop.bindPlanet(planet);
    PresentedFrame capture;
    const auto draw = [&] {
        const auto result = drawDesktop(graphics, desktop, &capture, &scene);
        require(result == DesktopFrameResult::Complete && capture.identity() &&
                    capture.identity()->planet == scene.prepared && scene.prepared.get() == planet.presented() &&
                    capture.identity()->frameNumber == planet.presentedFrameNumber(),
                std::format("flight draw did not present the prepared frame: {}", SDL_GetError()));
    };
    planet.start({42, 0, 14'415'511'680'000'000, 0}).value();
    const auto initial = committed(planet, 0);
    const auto revision = engine::planetRun::describeRevision(*initial).revision;
    draw();
    planet.pick(0.5, 0.5).value();
    planet.enterFlight().value();
    awaitTerrain(planet, initial);
    draw();
    const auto first = checkedFrame(capture, initial, revision, LocalTerrainPhase::ready);
    const auto pixels = centerPatch(capture);
    planet.advance(1).value();
    const auto next = committed(planet, 1);
    require(next->runIdentity == initial->runIdentity &&
                engine::planetRun::describeRevision(*next).revision == revision + 1,
            "expected one new committed revision in the same run");
    draw();
    const auto held = checkedFrame(capture, initial, revision + 1, LocalTerrainPhase::stale);
    require(first->flight == held->flight && first->flightTerrain == held->flightTerrain &&
                held->terrain == first->terrain && centerPatch(capture) == pixels,
            "a pending physical revision changed the retained image");
    awaitTerrain(planet, next);
    draw();
    const auto changed = checkedFrame(capture, next, revision + 1, LocalTerrainPhase::ready);
    require(changed->flight->eyeMeters == first->flight->eyeMeters && changed->flightTerrain != first->flightTerrain,
            "the stationary flight did not adopt the new physical revision");
    std::printf("[flight-stream] submitted %llu -> retained %llu -> submitted %llu | 32 x 32 RGB unchanged pending\n",
                static_cast<unsigned long long>(revision), static_cast<unsigned long long>(revision),
                static_cast<unsigned long long>(revision + 1));
}
} // namespace derivean::application::test
