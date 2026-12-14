#include "ui/PlanetDesktopTests.hpp"
#include "ui/Player.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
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
    player.edit("stepCount", "0", SDL_KMOD_CTRL);
    auto& warning = ui::element(player.document, "validation");
    require(warning.IsVisible(true) && warning.IsClassSet("error") && warning.GetInnerRML().contains("at least one"),
            "missing visible step count error");
    player.press("start");
    require(!player.planet.read().runIdentity && !ui::readForm(player.document), "zero steps started a run");
    player.size(867, 551, 2);
    player.refocus();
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

void checkInputs(const Player& player) {
    auto& planet = player.planet;
    const auto& frame = player.update();
    const auto expected =
        engine::planetView::pick(planetSource(*frame.status.snapshot), frame.view, frame.aspectRatio, 0.5, 0.5).value();
    player.key(SDLK_I);
    player.click(720 * player.density, 426 * player.density);
    const auto actual = player.update().selection.value().positionMeters;
    require(actual == expected.positionMeters,
            std::format("inspector toggle changed X from {} m to {} m before presentation",
                        expected.positionMeters.coordinateX, actual.coordinateX));

    player.key(SDLK_I);
    player.update();
    player.key(SDLK_F1);
    const auto& help = player.update();
    require(!planet.inspectorVisible() && help.viewport.w == player.desktop.planetViewport().w &&
                !player.desktop.inspectorVisible() && player.desktop.helpVisible() &&
                player.desktop.planetViewport().w == 1088 * player.density,
            "help must reserve a column without changing the inspector preference");
    for (unsigned count = 0; count < 12; ++count) {
        player.key(SDLK_TAB);
        require(player.document.GetContext()->GetFocusElement() == &ui::element(player.document, "closeHelp"),
                "focus escaped the help panel");
    }
    player.key(SDLK_ESCAPE);
    require(!player.update().inspectorVisible && !player.desktop.helpVisible() &&
                player.desktop.planetViewport().w == 1440 * player.density,
            "closing help changed the inspector or viewport");
    player.key(SDLK_I);
    player.update();

    player.press("zoomIn");
    player.press("zoomIn", 2);
    require(planet.view().zoom == 1.25 * 1.25, "rapid zoom lost a click");
    player.key(SDLK_R);
    auto failed = player.update();
    failed.status.phase = engine::planetRun::Phase::failed;
    failed.status.error = "Calculation error";
    player.desktop.updatePlanet(failed);
    ui::field(player.document, "destination").SetValue("a");
    player.press("runTo");
    const auto message = ui::element(player.document, "feedback").GetInnerRML();
    require(message.contains("Calculation error") && message.contains("Target step"),
            "invalid target or calculation error hidden in " + message);
    player.update();
}

void checkSection(const Player& player) {
    auto& planet = player.planet;
    const auto viewport = player.desktop.planetViewport();
    const auto pick = [&](float horizontal, float vertical) {
        player.click(viewport.x + horizontal * viewport.w, viewport.y + vertical * viewport.h);
        player.update();
    };
    pick(0.5f, 0.5f);
    require(planet.view().selection.has_value(), "click missed the center of the planet");
    player.press("section");
    require(player.update().view.section.has_value(), "section did not open");
    for (unsigned count = 0; count < 4; ++count) {
        player.key(SDLK_PLUS);
    }
    const auto offset = player.update().view.section->offsetMeters;
    pick(0.5f, 0.5f);
    require(planet.view().section->offsetMeters == offset, "click moved the enlarged cut");
    player.press("center");
    const auto& center = player.update();
    require(center.selection->positionMeters == center.status.snapshot->reference.centerOfMassMeters,
            "center mismatch");
    require(center.projection->marker.has_value(), "Center lost the marker after a click in a magnified section");
    player.key(SDLK_R);
    player.update();
    pick(0.645f, 0.379f);
    const auto basis = *planet.view().section;
    const auto marker = planet.presented()->projection->marker.value();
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
        require(change <= tolerance,
                std::format("{} moved section axes or marker by {} (limit {})", action, change, tolerance));
    };
    player.press("section");
    verify("reopening section");
    player.press("turnRight");
    require(planet.view().section->angleRadians > 0, "section did not turn");
    player.update();
    player.press("turnLeft");
    verify("turning +15 and -15 degrees");
    player.key(SDLK_RIGHT);
    player.key(SDLK_LEFT);
    verify("turning with arrow keys");
    player.press("zoomIn");
    const auto enlarged = player.update().projection.value().marker.value();
    require(std::hypot(marker.horizontal - enlarged.horizontal, marker.vertical - enlarged.vertical) <=
                128 * std::numeric_limits<double>::epsilon(),
            "section zoom moved the anchor");
    player.key(SDLK_R);
    verify("resetting zoom");
    player.press("top");
    player.key(SDLK_L);
    const auto& surface = player.update();
    require(surface.selection->depthMeters == 0 && surface.view.layer == engine::planetView::Layer::temperature,
            "return to surface or layer change failed");
}

void checkTime(const Player& player) {
    const auto position = player.planet.view().selection->positionMeters;
    player.edit("destination", "1");
    player.press("runTo");
    player.update();
    auto& feedback = ui::element(player.document, "feedback");
    require(feedback.IsVisible(true) && feedback.GetInnerRML().contains("ahead") &&
                feedback.GetScrollHeight() <= feedback.GetClientHeight() &&
                feedback.GetOffsetHeight() <= 100 * player.density,
            std::format("earlier target explanation {} x {} px, {} px content", feedback.GetOffsetWidth(),
                        feedback.GetOffsetHeight(), feedback.GetScrollHeight()));
    player.press("one");
    player.waitFor(3);
    player.key(SDLK_1, true);
    require(player.planet.read().targetStep == 3, "auto-repeat requested another step");
    player.press("two");
    player.waitFor(5);
    player.press("two", 2);
    const auto& frame = player.waitFor(5);
    require(frame.view.section && frame.selection->positionMeters == position &&
                ui::element(player.document, "age").GetInnerRML() == "2 855 000 000 yr",
            "jump lost fixed site or time");
    player.key(SDLK_N);
    player.update();
    require(!player.planet.presented() && player.planet.inspectorVisible() && !player.desktop.inspectorVisible() &&
                player.desktop.setupVisible(),
            "new planet form reports a visible inspector");
    player.key(SDLK_SPACE);
    player.key(SDLK_1);
    player.key(SDLK_2);
    player.key(SDLK_5);
    require(player.planet.read().targetStep == 5 && player.planet.read().phase == engine::planetRun::Phase::paused,
            "form leaked a time command to the planet");
    player.edit("targetStep", "9");
    player.key(SDLK_RETURN);
    require(player.planet.read().runIdentity == 1 && player.planet.view().selection->positionMeters == position,
            "invalid restart replaced the planet");
    player.press("cancel");
    require(player.update().inspectorVisible && !player.desktop.setupVisible(), "cancel lost inspector");
    player.edit("destination", "8");
    player.key(SDLK_5);
    require(player.planet.read().targetStep == 5, "typing triggered a shortcut");
    player.key(SDLK_RETURN);
    const auto& end = player.waitFor(8);
    require(end.status.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime, "automatic Day Time");
    const auto elapsed = end.status.snapshot->sample->time.elapsedSeconds;
    player.key(SDLK_G);
    require(player.document.GetContext()->GetFocusElement() != &ui::field(player.document, "destination"),
            "hidden destination has focus");
    player.press("enterDayTime");
    player.waitFor(8);
    require(ui::element(player.document, "goal").GetInnerRML() == "+0 s", "missing Day Time clock");
    player.press("oneSecond");
    player.waitFor(8);
    require(ui::element(player.document, "goal").GetInnerRML() == "+1 s" &&
                ui::element(player.document, "age").GetInnerRML() == "4 568 000 000 yr",
            "invisible Day Time second or rounded age");
    player.press("oneSecond", 2);
    require(player.waitFor(8).status.snapshot->sample->time.elapsedSeconds == elapsed + 1, "duplicate day interval");
    player.planet.advanceDayTime(simulation::time::ExactSeconds{1, 3}).value();
    player.waitFor(8);
    require(ui::element(player.document, "goal").GetInnerRML() == "+4/3 s", "lost fractional day interval");
}

} // namespace

bool verifyPlanetDesktop(render::device::GraphicsDevice& graphics, const input::DesktopEventQueue& events) {
    try {
        PlanetControl planet;
        ui::DiagnosticHud desktop;
        require(desktop.initialize(graphics, 1440, 900, 1, false, true), "desktop initialization");
        desktop.bindPlanet(planet);
        auto* context = Rml::GetContext("derivean-diagnostics-overlay");
        require(context && context->GetDocument(0), "missing RmlUi document");
        Player player{desktop, planet, *context->GetDocument(0), events, SDL_GetWindowID(graphics.windowHandle())};
        createPlanet(player);
        player.size(1440, 900, 2);
        checkInputs(player);
        checkSection(player);
        player.size(480, 380, 2);
        require(ui::element(player.document, "navigation").GetParentNode() ==
                    &ui::element(player.document, "inspection"),
                "camera controls cover the selection on the minimum desktop");
        player.size(867, 551, 2);
        checkTime(player);
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[planet-desktop] %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
