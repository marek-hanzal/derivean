#include "flight/CheckFlightDesktop.hpp"
#include "camera/fn/FlightProjection.hpp"
#include "flight/CheckFlightInput.hpp"
#include "flight/CheckFlightMouse.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet/fn/LocalTerrainRay.hpp"
#include "ui/Player.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <numbers>

namespace derivean::application::test {
void shift(const Player& player, bool down) {
    SDL_Event event{};
    event.type = down ? SDL_EVENT_KEY_DOWN : SDL_EVENT_KEY_UP;
    event.key.windowID = player.window;
    event.key.key = SDLK_LSHIFT;
    event.key.scancode = SDL_SCANCODE_LSHIFT;
    event.key.mod = down ? SDL_KMOD_LSHIFT : SDL_KMOD_NONE;
    event.key.down = down;
    player.dispatch(event);
}

namespace {
engine::camera::FlightView flightView(const Player& player) {
    const auto deadline = SDL_GetTicks() + 30'000;
    do {
        const auto& frame = player.update();
        const auto& local = frame.localTerrain;
        require(local && local->flight && !local->projection, "F did not open a perspective flight");
        require(local->phase != LocalTerrainPhase::failed, local->error);
        if (local->phase == LocalTerrainPhase::ready) {
            const auto& view = *local->flight;
            const auto& rectangle = frame.viewport;
            require(local->snapshot == frame.status.snapshot && local->appearance &&
                        view.revision == engine::planetRun::describeRevision(*frame.status.snapshot) &&
                        std::cmp_equal(view.viewport.widthPixels, rectangle.w) &&
                        std::cmp_equal(view.viewport.heightPixels, rectangle.h) &&
                        std::cmp_equal(view.viewport.leftPixels, rectangle.x) &&
                        std::cmp_equal(view.viewport.topPixels, rectangle.y),
                    "Flight changed the displayed sample or drawable pixel rectangle");
            return view;
        }
        SDL_Delay(1);
    } while (SDL_GetTicks() < deadline);
    throw std::runtime_error("Flight presentation timed out");
}

void forward(const Player& player, std::uint64_t timeNanoseconds, bool repeat = false) {
    SDL_Event event{};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key.timestamp = timeNanoseconds;
    event.key.key = SDLK_W;
    event.key.scancode = SDL_SCANCODE_W;
    event.key.repeat = repeat;
    player.desktop.handleEvent(event);
}

bool looking(const Player& player) {
    return SDL_GetWindowRelativeMouseMode(SDL_GetWindowFromID(player.window));
}

void relativeLook(const Player& player, std::uint64_t timeNanoseconds = SDL_GetTicksNS()) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_MOTION;
    event.motion.windowID = player.window;
    event.motion.timestamp = timeNanoseconds;
    event.motion.xrel = 120;
    player.desktop.handleEvent(event);
}

double yawRadians(const engine::camera::FlightView& first, const engine::camera::FlightView& last) {
    return std::acos(world::computeDotProduct(first.right, last.right));
}

void checkFlightDensity(Player player, const engine::camera::FlightView& initial) {
    player.key(SDLK_I);
    const auto inspected = flightView(player);
    require(!looking(player) && player.desktop.inspectorVisible() && inspected.viewport != initial.viewport,
            "The inspector did not release the flight pointer or reserve a panel");
    player.size(1440, 900, 1);
    const auto single = flightView(player);
    auto& planet = player.planet;
    const auto submitted = planet.presentedFrameNumber();
    const auto click = [&](float horizontal, float vertical, unsigned column, unsigned row) {
        const auto& view = *planet.presented()->localTerrain->flight;
        const auto ray = engine::camera::pixelRay(view, column, row).value();
        const auto expected = readLocalTerrainRay(*planet.presented()->localTerrain, ray);
        require(expected.selection.contact && expected.matter && !expected.matter->crossings.empty(),
                std::format("The density check needs a visible native surface at ({}, {})", column, row));
        player.click(horizontal * player.density, vertical * player.density);
        const auto picked = planet.localTerrain();
        require(
            picked && picked->selection && picked->reading &&
                picked->selection->voxel == expected.selection.contact->voxel &&
                picked->reading->positionMeters == expected.matter->crossings.front().positionMeters,
            std::format("The logical mouse point missed submitted pixel ({}, {}) at {}x", column, row, player.density));
    };

    // The resized layout is ready but the renderer cannot submit the next image.
    player.desktop.resizeViewport(2880, 1800, 2);
    planet.resizeViewport(2880, 1800, 2);
    const auto pending = planet.prepare().value();
    player.desktop.updatePlanet(*pending);
    require(player.document.GetContext()->Update() && pending->viewport.w == 2 * planet.presented()->viewport.w &&
                planet.presentedFrameNumber() == submitted && planet.presented()->localTerrain->flight == single,
            "Preparing a density change replaced the submitted image");
    click(360.25f, 213.25f, 360, 149);
    click(720.25f, 426.25f, 720, 362);
    player.density = 2;
    require(flightView(player) == inspected && planet.presentedFrameNumber() != submitted,
            "Density retry never reached the screen");
    click(360.25f, 213.25f, 720, 298);
    click(720.25f, 426.25f, 1440, 724);
    require(player.update().selection.has_value(), "The high-density flight pixel did not reach the inspector");
    player.key(SDLK_ESCAPE);
    require(looking(player) && flightView(player) == initial, "Escape did not return from inspection to free look");
}

void checkQueuedShift(const Player& player, const engine::camera::FlightView& view) {
    require(looking(player), "The flight pointer was not captured automatically");
    shift(player, true);
    relativeLook(player);
    shift(player, false);
    const auto turned = flightView(player);
    const auto angle = yawRadians(view, turned);
    require(std::abs(angle - 0.3) < 1e-12 && turned.eyeMeters == view.eyeMeters,
            std::format("Queued Shift and 120 relative units turned {} radians, expected 0.3", angle));
    shift(player, true);
    SDL_Event event{};
    event.type = SDL_EVENT_WINDOW_FOCUS_LOST;
    event.window.windowID = player.window;
    player.desktop.handleEvent(event);
    require(!looking(player), "Focus loss retained relative mode");
    relativeLook(player);
    const auto stale = SDL_GetTicksNS();
    event.type = SDL_EVENT_WINDOW_FOCUS_GAINED;
    player.desktop.handleEvent(event);
    relativeLook(player, stale - 1);
    require(looking(player) && turned == flightView(player), "Focus transfer turned the camera or lost free look");
    relativeLook(player);
    const auto normal = yawRadians(turned, flightView(player));
    require(std::abs(normal - 0.3) < 1e-12,
            std::format("First new motion after focus gain turned {} radians, expected 0.3", normal));
    player.refocus();
}

void checkFlightMap(const Player& player) {
    auto& planet = player.planet;
    planet.moveFlight({.turnRightRadians = 0.125, .lookUpRadians = -1}).value();
    SDL_Event wheel{};
    wheel.type = SDL_EVENT_MOUSE_WHEEL;
    wheel.wheel.windowID = player.window;
    wheel.wheel.y = 2;
    player.desktop.handleEvent(wheel);
    const auto visible = flightView(player);
    require(std::abs(visible.speedMetersPerSecond - 24) < 1e-12 && visible.pitchRadians == -std::numbers::pi / 2,
            std::format("Two wheel notches at nadir produced {} m/s, expected 24 m/s", visible.speedMetersPerSecond));
    require(looking(player), "Flight did not recapture after refocus");
    player.key(SDLK_TAB, false, SDL_KMOD_ALT);
    require(planet.flightActive() && looking(player), "Alt+Tab opened the map");
    const auto start = SDL_GetTicksNS();
    forward(player, start);
    relativeLook(player, start + 1'000'000);
    planet.moveFlight({.speedDoublings = -1, .outward = 1, .elapsedSeconds = 2}).value();
    player.key(SDLK_TAB, false, SDL_KMOD_RCTRL);
    const auto& map = player.update();
    require(map.mapObserver && !map.localTerrain && !planet.flightActive() &&
                map.mapObserver->originMeters == visible.eyeMeters && map.mapObserver->direction == visible.forward,
            "Tab used a pending move or the near plane instead of the submitted eye");
    require(!looking(player) && !player.desktop.advanceFlight(start + 50'000'000) && !planet.enterLocalTerrain() &&
                !planet.enterFlight() && !planet.moveFlight({.speedDoublings = 1}),
            "The map retained flight input or accepted a hidden camera edit");
    planet.pick(0.52, 0.5).value();
    require(player.update().selection.has_value(), "The map lost its own surface inspection");
    player.key(SDLK_TAB, false, SDL_KMOD_LSHIFT);
    wheel.wheel.mouse_x = (visible.viewport.leftPixels + visible.viewport.widthPixels / 2.f) / player.density;
    wheel.wheel.mouse_y = (visible.viewport.topPixels + visible.viewport.heightPixels / 2.f) / player.density;
    wheel.wheel.y = 1;
    player.desktop.handleEvent(wheel);
    require(looking(player) && !player.desktop.advanceFlight(start + 100'000'000) && visible == flightView(player),
            "Returning from a pick moved the camera, changed speed, or kept a held key");
    player.key(SDLK_TAB);
    player.key(SDLK_TAB);
    planet.moveFlight({.turnRightRadians = 0.4, .speedDoublings = 2}).value();
    player.key(SDLK_TAB);
    require(player.update().mapObserver.has_value(), "Rapid map reopen lost the submitted camera");
    player.key(SDLK_ESCAPE);
    require(visible == flightView(player), "A rapid map reopen lost the heading or speed at nadir");
}
} // namespace

void checkFlightDesktop(const Player& player) {
    checkFlightInput();
    checkFlightMouse(player.window);
    const auto& before = player.update();
    require(before.view.selection && before.view.section, "Flight from a cut needs a selected site");
    const auto snapshot = before.status.snapshot;
    const auto section = *before.view.section;
    const auto position = before.view.selection->positionMeters;
    player.refocus();
    player.key(SDLK_F);
    const auto entry = flightView(player);
    require(looking(player) && !player.desktop.inspectorVisible() && entry.viewport.leftPixels == 0 &&
                entry.viewport.topPixels == 0 && entry.viewport.widthPixels == player.desktop.widthPixels() &&
                entry.viewport.heightPixels == player.desktop.heightPixels() && entry.speedMetersPerSecond == 12 &&
                std::abs(entry.pitchRadians + 0.035) < 1e-12,
            "F did not open an unobstructed view just below the horizon at 12 m/s");
    player.planet.moveFlight({.lookUpRadians = -std::numbers::pi}).value();
    const auto initial = flightView(player);
    checkFlightDensity(player, initial);
    forward(player, 1'000'000'000);
    require(player.desktop.advanceFlight(1'050'000'000), "A held key did not move the paused view");
    const auto moved = flightView(player);
    const auto distance = world::computeVectorLength(world::subtractVectors(initial.eyeMeters, moved.eyeMeters));
    require(std::abs(distance - 0.6) < 4e-9, std::format("W moved {} m, expected 0.6 m within 4 nm", distance));
    player.refocus();
    forward(player, 1'060'000'000, true);
    require(!player.desktop.advanceFlight(1'080'000'000) && moved == flightView(player),
            "Flight kept moving after focus change and repeat");
    forward(player, 1'100'000'000);
    player.key(SDLK_F1);
    require(!looking(player), "Help retained relative mode");
    player.update();
    player.key(SDLK_ESCAPE);
    require(looking(player) && !player.desktop.advanceFlight(1'150'000'000) && moved == flightView(player),
            "Help changed the stored pose or kept movement pressed");
    auto resized = player;
    resized.size(900, 700, 1);
    const auto narrow = flightView(resized);
    require(narrow.eyeMeters == moved.eyeMeters && narrow.forward == moved.forward && narrow.viewport != moved.viewport,
            "Changing scale moved the camera or retained a stale viewport");
    resized.size(1440, 900, 2);
    require(flightView(resized) == moved, "Returning to the original drawable changed the camera");
    checkQueuedShift(player, moved);
    checkFlightMap(player);
    player.key(SDLK_ESCAPE);
    const auto& restored = player.update();
    require(!looking(player) && restored.inspectorVisible && !restored.localTerrain &&
                restored.status.snapshot == snapshot && restored.view.selection &&
                restored.view.selection->positionMeters == position && restored.view.section &&
                restored.view.section->right == section.right && restored.view.section->up == section.up,
            "Leaving flight lost the original sample, section or selection");
}
} // namespace derivean::application::test
