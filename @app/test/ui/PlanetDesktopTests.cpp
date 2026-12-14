#include "ui/PlanetDesktopTests.hpp"
#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <RmlUi/Core/Core.h>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::application::test {
namespace {
void require(bool condition, const std::string& reason) {
    if (!condition) {
        throw std::runtime_error(reason);
    }
}

struct Player {
    ui::DiagnosticHud& desktop;
    PlanetControl& planet;
    Rml::ElementDocument& document;
    float density = 1;

    const PlanetFrame& update() const {
        auto prepared = planet.prepare();
        require(prepared.has_value(), prepared ? "" : prepared.error());
        desktop.updatePlanet(**prepared);
        require(document.GetContext()->Update(), "layout failed");
        planet.publish(*prepared);
        return **prepared;
    }

    void size(unsigned width, unsigned height, unsigned scale) {
        density = static_cast<float>(scale);
        desktop.resizeViewport(width * scale, height * scale, density);
        planet.resizeViewport(width * scale, height * scale, density);
        update();
    }

    void key(SDL_Keycode code, bool repeat = false, SDL_Keymod modifiers = SDL_KMOD_NONE) const {
        SDL_Event event{};
        event.type = SDL_EVENT_KEY_DOWN;
        event.key.key = code;
        event.key.mod = modifiers;
        event.key.repeat = repeat;
        desktop.handleEvent(event);
    }

    void click(float horizontal, float vertical, Uint8 clicks = 1) const {
        SDL_Event event{};
        event.button.x = horizontal / density;
        event.button.y = vertical / density;
        event.button.button = SDL_BUTTON_LEFT;
        event.button.clicks = clicks;
        event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
        desktop.handleEvent(event);
        event.type = SDL_EVENT_MOUSE_BUTTON_UP;
        desktop.handleEvent(event);
    }

    void press(const char* identifier, Uint8 clicks = 1) const {
        auto& button = ui::element(document, identifier);
        const auto offset = button.GetAbsoluteOffset(Rml::BoxArea::Border);
        require(button.IsVisible(true) && offset.x >= 0 && offset.y >= 0 &&
                    offset.x + button.GetOffsetWidth() <= desktop.widthPixels() &&
                    offset.y + button.GetOffsetHeight() <= desktop.heightPixels(),
                std::format("{} is outside the viewport", identifier));
        click(offset.x + button.GetOffsetWidth() / 2, offset.y + button.GetOffsetHeight() / 2, clicks);
    }

    void edit(const char* identifier, const char* text) const {
        press(identifier);
        key(SDLK_A, false, SDL_KMOD_GUI);
        SDL_Event event{};
        event.type = SDL_EVENT_TEXT_INPUT;
        event.text.text = text;
        desktop.handleEvent(event);
        require(ui::field(document, identifier).GetValue() == text,
                std::format("could not enter {} in {}", text, identifier));
        update();
    }

    const PlanetFrame& waitFor(std::uint64_t step) const {
        const auto deadline = SDL_GetTicks() + 30000;
        while (SDL_GetTicks() < deadline) {
            const auto status = planet.read();
            require(status.phase != engine::planetRun::Phase::failed, status.error);
            if (status.phase == engine::planetRun::Phase::paused && status.snapshot) {
                const auto actual = status.snapshot->sample->time.step;
                require(step == actual, std::format("expected step {}, got {}", step, actual));
                return update();
            }
            SDL_Delay(2);
        }
        throw std::runtime_error(std::format("timed out waiting for step {}", step));
    }
};

void createPlanet(Player& player) {
    player.size(480, 380, 2);
    player.press("coarse");
    player.edit("seed", "18446744073709551615");
    player.edit("stepCount", "18446744073709551615");
    player.edit("targetStep", "18446744073709551615");
    constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
    require(ui::readForm(player.document) == engine::planetRun::Configuration{maximum, 0, maximum, maximum},
            "64-bit configuration changed");
    player.edit("seed", "18446744073709551616");
    player.key(SDLK_RETURN);
    require(!player.planet.read().runIdentity && !ui::readForm(player.document), "overflow started a run");
    player.edit("seed", "0");
    player.edit("stepCount", "0");
    player.press("start");
    require(!player.planet.read().runIdentity && !ui::readForm(player.document), "zero steps started a run");
    player.edit("stepCount", "8");
    player.edit("targetStep", "2");
    require(ui::element(player.document, "preview").GetInnerRML() == "1 142 000 000 yr", "wrong age at step 2/8");
    player.press("start");
    player.key(SDLK_RETURN, true);
    const auto& frame = player.waitFor(2);
    require(frame.status.runIdentity == 1 && frame.status.configuration.seed == 0 &&
                frame.status.snapshot->sample->matter->fields->extents.size() == 200,
            "wrong seeded planet");
}

bool checkSection(const Player& player) {
    auto& planet = player.planet;
    player.key(SDLK_I);
    player.update();
    const auto viewport = player.desktop.planetViewport();
    const auto pick = [&](float horizontal, float vertical) {
        player.click(viewport.x + horizontal * viewport.w, viewport.y + vertical * viewport.h);
        player.update();
    };
    pick(0.5f, 0.5f);
    require(planet.view().selection.has_value(), "click missed the center of the planet");
    player.press("section");
    player.update();
    require(planet.view().section.has_value(), "section did not open");
    pick(0.645f, 0.379f);
    const auto basis = *planet.view().section;
    const auto marker = planet.presented()->projection->marker.value();
    bool stable = true;
    const auto verify = [&](const char* action) {
        const auto& frame = player.update();
        const auto& section = frame.view.section.value();
        const auto actual = frame.projection->marker.value();
        // One turn and its inverse allow roundoff only in the orthonormal basis and projection.
        constexpr double tolerance = 128 * std::numeric_limits<double>::epsilon();
        const double change =
            std::max({world::computeVectorLength(world::subtractVectors(section.right, basis.right)),
                      world::computeVectorLength(world::subtractVectors(section.up, basis.up)),
                      std::hypot(marker.horizontal - actual.horizontal, marker.vertical - actual.vertical)});
        if (!(change <= tolerance)) {
            std::fprintf(stderr, "[planet-desktop] %s moved marker (%g, %g) to (%g, %g), change %g exceeds %g\n",
                         action, marker.horizontal, marker.vertical, actual.horizontal, actual.vertical, change,
                         tolerance);
            stable = false;
        }
    };
    player.press("section");
    verify("reopening section");
    player.press("turnRight");
    require(planet.view().section->angleRadians > 0, "section did not turn");
    player.update();
    player.press("turnLeft");
    verify("turning +15 and -15 degrees");
    player.press("center");
    const auto& center = player.update();
    require(center.selection->positionMeters == center.status.snapshot->reference.centerOfMassMeters,
            "center mismatch");
    player.press("top");
    player.key(SDLK_L);
    const auto& surface = player.update();
    require(surface.selection->depthMeters == 0 && surface.view.layer == engine::planetView::Layer::temperature,
            "return to surface or layer change failed");
    return stable;
}

void checkTime(const Player& player) {
    const auto position = player.planet.view().selection->positionMeters;
    player.key(SDLK_1);
    player.key(SDLK_1, true);
    player.waitFor(3);
    player.press("two");
    player.waitFor(5);
    player.press("two", 2);
    const auto& frame = player.waitFor(5);
    require(frame.view.section && frame.selection->positionMeters == position &&
                ui::element(player.document, "age").GetInnerRML() == "2 855 000 000 yr",
            "jump lost fixed site or time");
    player.key(SDLK_N);
    player.update();
    player.edit("targetStep", "9");
    player.key(SDLK_RETURN);
    require(player.planet.read().runIdentity == 1 && player.planet.view().selection->positionMeters == position,
            "invalid restart replaced the planet");
    player.press("cancel");
    player.update();
    player.edit("destination", "8");
    player.key(SDLK_5);
    require(player.planet.read().targetStep == 5, "typing triggered a shortcut");
    player.key(SDLK_RETURN);
    const auto& end = player.waitFor(8);
    require(end.status.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime, "automatic Day Time");
    const auto elapsed = end.status.snapshot->sample->time.elapsedSeconds;
    player.press("enterDayTime");
    player.waitFor(8);
    player.press("oneSecond");
    player.waitFor(8);
    player.press("oneSecond", 2);
    require(player.waitFor(8).status.snapshot->sample->time.elapsedSeconds == elapsed + 1, "duplicate day interval");
}

} // namespace

bool verifyPlanetDesktop(render::device::GraphicsDevice& graphics) {
    try {
        PlanetControl planet;
        ui::DiagnosticHud desktop;
        require(desktop.initialize(graphics, 1440, 900, 1, false, true), "desktop initialization");
        desktop.bindPlanet(planet);
        auto* context = Rml::GetContext("derivean-diagnostics-overlay");
        require(context && context->GetDocument(0), "missing RmlUi document");
        Player player{desktop, planet, *context->GetDocument(0)};
        createPlanet(player);
        player.size(1440, 900, 2);
        const bool stable = checkSection(player);
        checkTime(player);
        return stable;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[planet-desktop] %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
