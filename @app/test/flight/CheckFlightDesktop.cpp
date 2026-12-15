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

void capturePointer(const Player& player, const engine::camera::FlightView& view) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    event.button.windowID = player.window;
    event.button.button = SDL_BUTTON_RIGHT;
    event.button.x = (view.viewport.leftPixels + view.viewport.widthPixels / 2.f) / player.density;
    event.button.y = (view.viewport.topPixels + view.viewport.heightPixels / 2.f) / player.density;
    player.desktop.handleEvent(event);
    require(SDL_GetWindowRelativeMouseMode(SDL_GetWindowFromID(player.window)),
            "Right button did not capture the flight pointer");
}

void shift(const Player& player, bool down) {
    SDL_Event event{};
    event.type = down ? SDL_EVENT_KEY_DOWN : SDL_EVENT_KEY_UP;
    event.key.windowID = player.window;
    event.key.key = SDLK_LSHIFT;
    event.key.scancode = SDL_SCANCODE_LSHIFT;
    event.key.mod = down ? SDL_KMOD_LSHIFT : SDL_KMOD_NONE;
    event.key.down = down;
    player.desktop.handleEvent(event);
}

void relativeLook(const Player& player) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_MOTION;
    event.motion.windowID = player.window;
    event.motion.xrel = 120;
    player.desktop.handleEvent(event);
}

double yawDegrees(const engine::camera::FlightView& first, const engine::camera::FlightView& last) {
    return std::acos(world::computeDotProduct(first.right, last.right)) * 180 / std::numbers::pi;
}

void checkFlightDensity(Player player, const engine::camera::FlightView& initial) {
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
    require(flightView(player) == initial && planet.presentedFrameNumber() != submitted,
            "Density retry never reached the screen");
    click(360.25f, 213.25f, 720, 298);
    click(720.25f, 426.25f, 1440, 724);
    require(player.update().selection.has_value(), "The high-density flight pixel did not reach the inspector");
}

void checkQueuedShift(const Player& player, const engine::camera::FlightView& view) {
    capturePointer(player, view);
    // All three events arrive before the next update. SDL's global modifier state has already advanced.
    shift(player, true);
    relativeLook(player);
    shift(player, false);
    const auto precise = flightView(player);
    const auto angle = yawDegrees(view, precise);
    require(std::abs(angle - 4.5) < 1e-10 && precise.eyeMeters == view.eyeMeters,
            std::format("Queued Shift and 120 relative units turned {} degrees, expected 4.5", angle));
    shift(player, true);
    player.refocus();
    require(!SDL_GetWindowRelativeMouseMode(SDL_GetWindowFromID(player.window)), "Focus loss retained relative mode");
    relativeLook(player);
    require(precise == flightView(player), "First pointer event after focus transfer changed the camera");
    capturePointer(player, precise);
    relativeLook(player);
    const auto normal = yawDegrees(precise, flightView(player));
    require(std::abs(normal - 18) < 1e-10,
            std::format("Shift after focus loss turned {} degrees, expected 18", normal));
    player.refocus();
}

void checkFlightMap(const Player& player) {
    auto& planet = player.planet;
    planet.moveFlight({.turnRightRadians = 0.125, .lookUpRadians = -1, .speedDoublings = 3}).value();
    const auto visible = flightView(player);
    require(visible.speedMetersPerSecond == 8 && visible.pitchRadians == -std::numbers::pi / 2,
            "The map check requires a pitched-down flight and a non-default speed");
    capturePointer(player, visible);
    forward(player, 2'000'000'000);
    relativeLook(player);
    planet.moveFlight({.speedDoublings = -1, .outward = 1, .elapsedSeconds = 2}).value();
    player.key(SDLK_TAB);
    const auto& map = player.update();
    require(map.mapObserver && !map.localTerrain && !planet.flightActive() &&
                map.mapObserver->originMeters == visible.eyeMeters && map.mapObserver->direction == visible.forward,
            "Tab used a pending move or the near plane instead of the submitted eye");
    require(!SDL_GetWindowRelativeMouseMode(SDL_GetWindowFromID(player.window)) &&
                !player.desktop.advanceFlight(2'050'000'000) && !planet.enterLocalTerrain() && !planet.enterFlight() &&
                !planet.moveFlight({.speedDoublings = 1}),
            "The map retained flight input or accepted a hidden camera edit");
    planet.pick(0.52, 0.5).value();
    require(player.update().selection.has_value(), "The map lost its own surface inspection");
    player.key(SDLK_TAB);
    SDL_Event wheel{};
    wheel.type = SDL_EVENT_MOUSE_WHEEL;
    wheel.wheel.mouse_x = (visible.viewport.leftPixels + visible.viewport.widthPixels / 2.f) / player.density;
    wheel.wheel.mouse_y = (visible.viewport.topPixels + visible.viewport.heightPixels / 2.f) / player.density;
    wheel.wheel.y = 1;
    player.desktop.handleEvent(wheel);
    require(!player.desktop.advanceFlight(2'100'000'000) && visible == flightView(player),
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
    const auto initial = flightView(player);
    require(ui::element(player.document, "localTerrainStatus").GetInnerRML().contains("1 m/s"),
            "The selected flight speed was not shown");
    checkFlightDensity(player, initial);
    forward(player, 1'000'000'000);
    require(player.desktop.advanceFlight(1'050'000'000), "A held key did not move the paused view");
    const auto moved = flightView(player);
    const auto distance = world::computeVectorLength(world::subtractVectors(initial.eyeMeters, moved.eyeMeters));
    require(std::abs(distance - 0.05) < 4e-9, std::format("W moved {} m, expected 0.05 m within 4 nm", distance));
    player.refocus();
    forward(player, 1'060'000'000, true);
    require(!player.desktop.advanceFlight(1'080'000'000) && moved == flightView(player),
            "Flight kept moving after focus change and repeat");
    forward(player, 1'100'000'000);
    player.key(SDLK_F1);
    player.update();
    player.key(SDLK_ESCAPE);
    require(!player.desktop.advanceFlight(1'150'000'000) && moved == flightView(player),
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
    require(!restored.localTerrain && restored.status.snapshot == snapshot && restored.view.selection &&
                restored.view.selection->positionMeters == position && restored.view.section &&
                restored.view.section->right == section.right && restored.view.section->up == section.up,
            "Leaving flight lost the original sample, section or selection");
}
} // namespace derivean::application::test
