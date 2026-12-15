#include "camera/fn/FlightProjection.hpp"
#include "flight-selection/FlightMapControls.hpp"
#include "flight/CheckFlightDesktop.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "ui/Player.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::application::test {
namespace {
void movementKey(const Player& player, SDL_Scancode code, bool down, std::uint64_t timeNanoseconds,
                 SDL_Keymod modifiers = SDL_KMOD_NONE) {
    SDL_Event event{};
    event.type = down ? SDL_EVENT_KEY_DOWN : SDL_EVENT_KEY_UP;
    event.key.scancode = code;
    event.key.key = SDL_GetKeyFromScancode(code, modifiers, true);
    event.key.mod = modifiers;
    event.key.down = down;
    event.key.timestamp = timeNanoseconds;
    player.desktop.handleEvent(event);
}

void checkSight(const Player& player, const SDL_Rect& viewport) {
    auto& sight = ui::element(player.document, "crosshair");
    const auto offset = sight.GetAbsoluteOffset(Rml::BoxArea::Border);
    require(sight.IsVisible(true) && offset.x + sight.GetOffsetWidth() / 2 == viewport.x + viewport.w / 2.f &&
                offset.y + sight.GetOffsetHeight() / 2 == viewport.y + viewport.h / 2.f,
            "The crosshair missed the center of the drawable viewport");
}

PlanetControl::Frame preparedArrival(PlanetControl& planet) {
    const auto source = planet.presented();
    PlanetControl::Frame candidate;
    flightMap::until("Native arrival timed out", [&] {
        candidate = planet.prepare().value();
        const auto& request = planet.surfaceFlight().value();
        require(request.error.empty(), request.error);
        require(planet.presented() == source && planet.localTerrain() == source->localTerrain,
                "Preparation installed an unsubmitted flight");
        return request.arrival != nullptr;
    });
    const auto& local = *candidate->localTerrain;
    const auto ray = engine::camera::cameraRay(*local.flight, 0.5, 0.5).value();
    const auto reading = readLocalTerrainRay(local, ray);
    require(local.appearance && local.terrain && local.terrain->collision && reading.selection.contact &&
                reading.collision.contact && reading.matter && !reading.matter->crossings.empty() &&
                candidate->status.snapshot == source->status.snapshot,
            "The destination had no visible native wall, physical crossing or Jolt contact");
    return candidate;
}
} // namespace

void checkSurfaceFlight(const Player& player) {
    auto& planet = player.planet;
    const auto initial = flightMap::departure(planet);
    player.refocus();
    checkSight(player, player.update().viewport);
    require(SDL_GetWindowRelativeMouseMode(SDL_GetWindowFromID(player.window)),
            "A flight published after setup did not capture before the next input batch");
    player.key(SDLK_I);
    shift(player, true);
    require(player.update().inspectorVisible && !planet.surfaceFlight(), "Shift + inspector escaped into flight");
    player.press("daylight");
    require(player.update().localTerrain->daylight != initial->daylight && !planet.surfaceFlight(),
            "Shift + navigation button escaped into flight");
    shift(player, false);
    player.key(SDLK_ESCAPE);
    player.update();
    planet.moveFlight({.lookUpRadians = -std::numbers::pi, .outward = 1, .elapsedSeconds = 16}).value();
    flightMap::until("Orbital flight did not settle", [&] {
        return player.update().localTerrain->phase == LocalTerrainPhase::ready;
    });
    shift(player, true);
    SDL_Event resize{};
    resize.type = SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED;
    resize.window.windowID = player.window;
    player.desktop.handleEvent(resize);
    player.click(720, 450);
    require(!planet.presented() && !planet.surfaceFlight(), "Resize accepted a click before the replacement frame");
    shift(player, false);
    player.update();
    player.key(SDLK_TAB);
    player.update();
    shift(player, true);
    player.press("localTerrain");
    const auto source = player.submit();
    checkSight(player, source->viewport);
    const auto number = planet.presentedFrameNumber();
    const auto& local = *source->localTerrain;
    const auto ray = engine::camera::cameraRay(*local.flight, 0.5, 0.5).value();
    const auto physical = readLocalTerrainRay(local, ray).matter.value().crossings.at(0);
    require(!local.terrain && physical.distanceMeters > 16000, "Expected an exterior-only flight");

    // A turn and a click can arrive before another draw. Neither the pointer nor the queued eye owns this ray.
    planet.moveFlight({.lookUpRadians = std::numbers::pi}).value();
    player.click(source->viewport.w * 0.75f, source->viewport.y + source->viewport.h * 0.65f);
    require(planet.surfaceFlight().has_value(), "Return from the map lost the held Shift modifier");
    const auto first = planet.surfaceFlight()->requestNumber;
    player.click(source->viewport.w / 2.f, source->viewport.y + source->viewport.h / 2.f, 2);
    shift(player, false);
    const auto& request = planet.surfaceFlight().value();
    require(request.requestNumber == first + 1 && request.frameNumber == number &&
                request.source == source->status.snapshot && request.ray.originMeters == ray.originMeters &&
                request.ray.direction == ray.direction && request.target.crossing == physical &&
                planet.localTerrain() == source->localTerrain,
            "Rapid Shift + clicks lost their submitted optical center or request identity");
    const auto arrival = preparedArrival(planet);
    const auto start = SDL_GetTicksNS();
    movementKey(player, SDL_SCANCODE_SPACE, true, start);
    movementKey(player, SDL_SCANCODE_D, true, start);
    require(planet.publish(arrival) && planet.flightActive() && planet.read().snapshot == initial->snapshot &&
                !request.source && !request.arrival && request.error.empty(),
            "The latest request failed to switch once while paused");
    player.desktop.resumeFlight(start + 16'000'000);
    const auto eye = planet.localTerrain()->flight->eyeMeters;
    // D was released during the 16 ms submission. Only Space should move, for the remaining 4 ms.
    movementKey(player, SDL_SCANCODE_D, false, start + 12'000'000);
    require(player.desktop.advanceFlight(start + 20'000'000), "The held Space key did not resume after arrival");
    movementKey(player, SDL_SCANCODE_SPACE, false, start + 20'000'000);
    const auto travel = world::subtractVectors(planet.localTerrain()->flight->eyeMeters, eye);
    const auto expected = world::scaleVector(arrival->localTerrain->flight->outward, 4.096);
    require(world::computeVectorLength(world::subtractVectors(travel, expected)) < 1e-8,
            "The destination inherited movement from before its submission");

    // 2 ms at cruise, 4 ms with the V4 ground boost, then another 2 ms at cruise.
    const auto departure = planet.localTerrain()->flight.value();
    movementKey(player, SDL_SCANCODE_SPACE, true, start + 21'000'000);
    movementKey(player, SDL_SCANCODE_RSHIFT, true, start + 23'000'000, SDL_KMOD_RSHIFT);
    movementKey(player, SDL_SCANCODE_RSHIFT, false, start + 27'000'000);
    movementKey(player, SDL_SCANCODE_SPACE, false, start + 29'000'000);
    const auto boosted = planet.localTerrain()->flight.value();
    const auto displacement = world::subtractVectors(boosted.eyeMeters, departure.eyeMeters);
    require(boosted.speedMetersPerSecond == 1024 && planet.read().phase == engine::planetRun::Phase::paused &&
                world::computeVectorLength(
                    world::subtractVectors(displacement, world::scaleVector(departure.outward, 29.696))) < 1e-8,
            "Shift did not preserve cruise speed and paused time across the 29.696 m climb");

    player.update();
    player.key(SDLK_TAB);
    player.update();
    planet.pick(0.52, 0.5).value();
    player.key(SDLK_F1);
    const auto guide = player.submit();
    require(player.desktop.helpVisible() && requestMapSurfaceTarget(*guide, planet.read()) &&
                !planet.requestSurfaceFlight(),
            "A remote request bypassed the open map guide");
    player.key(SDLK_ESCAPE);
    const auto map = player.submit();
    const auto selected = requestMapSurfaceTarget(*map, planet.read()).value();
    require(!ui::element(player.document, "crosshair").IsVisible(true), "Flight sight leaked onto the map");
    player.press("flyHere");
    require(planet.mapActive() && planet.surfaceFlight() &&
                planet.surfaceFlight()->target.crossing.positionMeters == selected.positionMeters,
            "Map confirmation did not use the submitted selection");
    const auto obsolete = preparedArrival(planet);
    planet.advance(1).value();
    flightMap::awaitStep(planet, 1);
    bool attached = false;
    const auto stale = planet.publish(obsolete, true, [&](bool accepted) {
        attached = accepted;
        return true;
    });
    require(!attached && !stale && planet.presented() == map.get() && planet.mapActive() &&
                !planet.surfaceFlight()->error.empty() && !planet.requestSurfaceFlight(),
            "A physical commit between prepare and publish moved the eye or accepted a stale map");
}
} // namespace derivean::application::test
