#include "ui/PlanetSetupTests.hpp"
#include "flight/CheckFlightDesktop.hpp"
#include "terrain-stream/WaitUntil.hpp"
#include "ui/Player.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include <cmath>
#include <format>
#include <limits>
#include <numbers>

namespace derivean::application::test {
namespace {
void checkFlightRefusal(const Player& player) {
    player.refocus();
    player.planet.moveFlight({.lookUpRadians = std::numbers::pi}).value();
    engine::test::waitUntil("The sky view did not settle", [&] {
        return player.update().localTerrain->phase == LocalTerrainPhase::ready;
    });
    const auto area = player.desktop.planetViewport();
    auto& feedback = ui::element(player.document, "feedback");
    shift(player, true);
    for (unsigned attempt = 0; attempt < 2; ++attempt) {
        player.click(area.w / 2.f, area.h / 2.f);
        player.update();
        require(!player.planet.surfaceFlight() && feedback.IsVisible(true) &&
                    feedback.GetInnerRML().contains("misses the planet"),
                "A Shift + click into the sky lost its refusal");
        if (attempt == 1) {
            // A paused scene can reuse its prepared frame across both menu changes, skipping updatePlanet.
            player.key(SDLK_N);
            require(player.desktop.setupVisible(), "New planet did not cover flight");
            player.key(SDLK_ESCAPE);
            require(!player.desktop.setupVisible() && player.document.GetContext()->Update() &&
                        feedback.IsVisible(true),
                    "Closing setup lost the pending refusal");
        }
        require(player.desktop.expireFlightFeedback(SDL_GetTicks() + 3501), "Flight refusal had no deadline");
        player.update();
        require(!feedback.IsVisible(true) && feedback.GetInnerRML().empty(), "A redraw retained the expired refusal");
    }
    shift(player, false);
}

void checkGlobeFlight(const Player& player) {
    auto& planet = player.planet;
    const auto visible = [&](const char* identifier) {
        return ui::element(player.document, identifier).IsVisible(true);
    };
    const auto globe = player.submit();
    require(globe->projection && !globe->view.selection && globe->inspectorVisible && visible("enterFlight"),
            "The globe needs a visible flight action even without a site");
    const auto expected =
        engine::planetView::pick(planetSource(*globe->status.snapshot), globe->view, globe->aspectRatio, 0.5, 0.5)
            .value();
    player.press("enterFlight");
    require(planet.flightActive() && !planet.inspectorVisible() && !planet.presented(),
            "Fly failed to release the old globe and inspector");
    const auto first = player.submit();
    require(first->localTerrain && visible("crosshair") == static_cast<bool>(first->localTerrain->flightTerrain),
            "The crosshair must appear with the first terrain image");
    engine::test::waitUntil("The player's terrain did not appear", [&] {
        planet.pumpLocalTerrain();
        const auto terrain = planet.localTerrain();
        require(terrain && terrain->error.empty(), terrain ? terrain->error : "missing flight terrain");
        return terrain->phase == LocalTerrainPhase::ready;
    });
    const auto flight = player.submit();
    const auto area = player.desktop.planetViewport();
    require(flight->status.snapshot == globe->status.snapshot && flight->view.selection &&
                flight->view.selection->positionMeters == expected.positionMeters && !flight->inspectorVisible &&
                flight->localTerrain && flight->localTerrain->flight && !flight->localTerrain->projection &&
                flight->localTerrain->flight->viewport == engine::camera::FlightViewport{0, 0, 2880, 1800} &&
                SDL_RectsEqual(&area, &flight->viewport) && area.x == 0 && area.y == 0 && area.w == 2880 &&
                area.h == 1800 && visible("crosshair"),
            "Fly missed the center, changed the physical sample or cropped the drawable");
    for (const auto* control : {"header", "navigation", "timeline", "localTerrainStatus", "feedback", "details",
                                "setup", "launch", "launchTip", "guide", "mapOverlay"}) {
        require(!visible(control), std::format("{} remained visible during flight", control));
    }
    player.refocus();
    for (const auto key : {SDLK_RIGHT, SDLK_PLUS}) {
        player.key(key);
        require(player.document.GetContext()->Update() && planet.flightActive() && !visible("feedback"),
                "An orthographic shortcut reached free flight: " +
                    ui::element(player.document, "feedback").GetInnerRML());
    }
    player.key(SDLK_I);
    const auto panel = player.submit();
    require(panel->inspectorVisible && visible("details") && panel->viewport.w < area.w &&
                ui::element(player.document, "localTerrain").GetInnerRML() == "Back to globe [V]" &&
                ui::element(player.document, "localTerrainStatus").GetInnerRML().contains("Esc to close panel"),
            "The inspector did not reserve its column or explain how to return");
    player.key(SDLK_ESCAPE);
    const auto resumed = player.submit();
    require(!resumed->inspectorVisible && resumed->localTerrain &&
                resumed->localTerrain->flight == flight->localTerrain->flight && !visible("header"),
            "Escape did not restore the full flight view");
    checkFlightRefusal(player);
    player.key(SDLK_ESCAPE);
    const auto& restored = player.update();
    require(planet.inspectorVisible() && restored.inspectorVisible && restored.projection &&
                restored.status.snapshot == globe->status.snapshot && restored.view.selection &&
                restored.view.selection->positionMeters == expected.positionMeters && visible("enterFlight") &&
                !visible("crosshair"),
            "Leaving flight lost the globe's inspector or selected site");
}
} // namespace

void verifyDesktopZeroAmplitude(const Player& player) {
    player.press("customPlanet");
    player.update();
    require(ui::field(player.document, "stepCount").GetValue() == "14415511680000000" &&
                ui::element(player.document, "stepDuration").GetInnerRML() == "10 s per step" &&
                ui::readForm(player.document) == engine::planetRun::Configuration{},
            "desktop did not start with the 10 s default");
    player.press("coarse");
    player.edit("mixingAmplitude", "-0.0");
    player.press("start");
    const auto& frame = player.waitFor(0);
    const double amplitude = frame.status.configuration.mixingAmplitude;
    require(amplitude == 0 && !std::signbit(amplitude), "desktop committed a signed zero for mixing amplitude");
    player.key(SDLK_I);
    player.update();
    checkGlobeFlight(player);
    const auto& initial = player.update();
    const auto readings = ui::element(player.document, "readings").GetInnerRML();
    require(initial.selection && initial.selection->velocityMetersPerSecond == world::Vector3Double{} &&
                initial.selection->acceleration && initial.view.selection->materialOrigin &&
                readings.contains("Following volume") && readings.contains("Velocity at site") &&
                !readings.contains("displacement") && !readings.contains("Volume change") &&
                !readings.contains("Temperature change"),
            "step zero lost instantaneous motion or displayed changes without an earlier observation");
    player.press("newPlanet");
    player.update();
    require(ui::field(player.document, "mixingAmplitude").GetValue() == "0", "form reopened with a signed zero");
}

void createDesktopPlanet(const Player& player) {
    require(ui::element(player.document, "play").IsVisible(true) &&
                ui::element(player.document, "loadPlanet").IsVisible(true) &&
                !ui::element(player.document, "form").IsVisible(true),
            "Startup exposed the setup form");
    player.press("customPlanet");
    player.update();
    player.key(SDLK_ESCAPE);
    player.update();
    require(player.desktop.running() && ui::element(player.document, "play").IsVisible(true),
            "Escape quit instead of returning to Play");
    player.press("customPlanet");
    player.update();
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
    player.edit("stepCount", "0", SDL_KMOD_CTRL);
    auto& warning = ui::element(player.document, "validation");
    require(warning.IsVisible(true) && warning.IsClassSet("error") && warning.GetInnerRML().contains("at least one"),
            "missing visible step count error");
    player.press("start");
    require(!player.planet.read().runIdentity && !ui::readForm(player.document), "zero steps started a run");
    player.refocus();
    player.edit("stepCount", "8");
    player.edit("targetStep", "2");
    require(ui::element(player.document, "preview").GetInnerRML() == "1 142 000 000 yr", "wrong age at step 2/8");
    player.edit("mixingAmplitude", "1.01");
    player.key(SDLK_RETURN);
    require(!player.planet.read().runIdentity && warning.IsClassSet("error") &&
                warning.GetInnerRML().contains("0 to 1"),
            "out-of-range mixing amplitude started a run or hid the error");
    player.edit("mixingAmplitude", "0");
    require(ui::readForm(player.document) == engine::planetRun::Configuration{0, 0, 8, 2, 0},
            "zero mixing amplitude changed in the desktop form");
    player.edit("stepCount", "1441551168000000");
    require(ui::element(player.document, "preview").GetInnerRML() == "200 s" &&
                ui::element(player.document, "stepDuration").GetInnerRML() == "100 s per step",
            "wrong duration or age for two user-selected 100 s intervals");
    player.edit("stepCount", "14415511680000000");
    require(ui::element(player.document, "preview").GetInnerRML() == "20 s", "wrong age for two 10 s intervals");
    player.edit("mixingAmplitude", "0.01");
    player.press("start");
    player.key(SDLK_RETURN, true);
    const auto& frame = player.waitFor(2);
    const auto& snapshot = *frame.status.snapshot;
    const auto activePoints = snapshot.sample->matter->fields->extents.size();
    require(frame.status.runIdentity == 1 &&
                frame.status.configuration == engine::planetRun::Configuration{0, 0, 14'415'511'680'000'000, 2} &&
                snapshot.initialPointCount == 200 && activePoints >= snapshot.initialPointCount &&
                snapshot.sample->time.elapsedSeconds == 20 && snapshot.motion && snapshot.motion->substeps > 0 &&
                snapshot.motion->acceleration.size() == activePoints,
            std::format("wrong seeded planet at step 2: {} initial volumes, {} active volumes, mixing amplitude {}",
                        snapshot.initialPointCount, activePoints, frame.status.configuration.mixingAmplitude));
}
} // namespace derivean::application::test
