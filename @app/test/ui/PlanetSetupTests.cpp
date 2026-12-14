#include "ui/PlanetSetupTests.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include "planet-run/fn/ComputeBoundary.hpp"
#include "ui/Player.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include <cmath>
#include <format>
#include <limits>

namespace derivean::application::test {
namespace {
void checkDayClock(const Player& player) {
    // A separate S03 initial condition exercises the last boundary without changing the player's run or files.
    player.press("one");
    const auto& first = player.waitFor(1);
    PlanetFrame frame;
    frame.status = engine::test::planetRestart::finalBoundaryControl(first.status);
    player.desktop.updatePlanet(frame);
    require(player.document.GetContext()->Update() && ui::element(player.document, "enterDayTime").IsVisible(true),
            "final Deep Time boundary omitted the Day Time control");
    player.key(SDLK_G);
    require(player.document.GetContext()->GetFocusElement() != &ui::field(player.document, "destination"),
            "hidden destination has focus");
    engine::WorkQueue workers;
    engine::planetRun::PlanetModel model;
    const auto display = [&](const std::optional<simulation::time::ExactSeconds>& duration, std::string_view expected) {
        frame.status.snapshot = engine::test::planetChecks::checked(
            engine::planetRun::computeBoundary(model, workers, frame.status, {}, duration, !duration));
        player.desktop.updatePlanet(frame);
        require(player.document.GetContext()->Update() && ui::element(player.document, "oneSecond").IsVisible(true) &&
                    ui::element(player.document, "goal").GetInnerRML() == expected &&
                    ui::element(player.document, "age").GetInnerRML() == "4 568 000 000 yr",
                std::format("expected Day Time clock {} at the final Deep Time age", expected));
    };
    display({}, "+0 s");
    display(simulation::time::ExactSeconds{1}, "+1 s");
    display(simulation::time::ExactSeconds{1, 3}, "+4/3 s");
    require(player.planet.read().snapshot == first.status.snapshot, "Day Time clock control mutated the player run");
    player.update();
}
} // namespace

void verifyDesktopZeroAmplitude(const Player& player) {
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
    player.planet.pick(0.5, 0.5).value();
    const auto& initial = player.update();
    const auto readings = ui::element(player.document, "readings").GetInnerRML();
    require(initial.selection && initial.selection->velocityMetersPerSecond == world::Vector3Double{} &&
                initial.selection->acceleration && initial.view.selection->materialOrigin &&
                readings.contains("Following volume") && readings.contains("Velocity at site") &&
                !readings.contains("displacement") && !readings.contains("Volume change") &&
                !readings.contains("Temperature change"),
            "step zero lost instantaneous motion or displayed changes without an earlier observation");
    checkDayClock(player);
    player.press("newPlanet");
    player.update();
    require(ui::field(player.document, "mixingAmplitude").GetValue() == "0", "form reopened with a signed zero");
}

void createDesktopPlanet(const Player& player) {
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
