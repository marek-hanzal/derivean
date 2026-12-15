#include "ui/PlanetDesktopTests.hpp"
#include "flight/CheckFlightDesktop.hpp"
#include "terrain-stream/CheckFlightPublication.hpp"
#include "terrain-stream/CheckFlightSubmission.hpp"
#include "ui/LocalTerrainDesktopTests.hpp"
#include "ui/NeighborhoodDesktopTests.hpp"
#include "ui/PlanetSetupTests.hpp"
#include "ui/PlanetStoragePresentationTests.hpp"
#include "ui/Player.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <format>
#include <limits>
#include <stdexcept>

namespace derivean::application::test {
namespace {
void checkInputs(const Player& player) {
    auto& planet = player.planet;
    const auto& frame = player.update();
    const auto expected =
        engine::planetView::pick(planetSource(*frame.status.snapshot), frame.view, frame.aspectRatio, 0.5, 0.5).value();
    player.key(SDLK_I);
    player.click(720 * player.density, 426 * player.density);
    const auto& selected = player.update();
    const auto actual = selected.selection.value().positionMeters;
    require(actual == expected.positionMeters,
            std::format("inspector toggle changed X from {} m to {} m before presentation",
                        expected.positionMeters.coordinateX, actual.coordinateX));
    verifyDesktopNeighborhoods(player, selected);

    player.key(SDLK_I);
    const auto& hidden = player.update();
    require(hidden.selection && hidden.selection->neighborhoods.empty(),
            "hidden inspector left neighborhoods in the submitted frame");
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
    const auto& sample = player.update();
    require(sample.selection && sample.selection->acceleration && sample.selection->velocityMetersPerSecond &&
                sample.selection->trackedMaterial,
            "cut site is missing S10 readings");
    for (const auto* layer : {"pressureAcceleration", "gravityAcceleration", "resultantAcceleration", "speed"}) {
        player.press(layer);
        const auto& motion = player.update();
        const auto components = ui::element(player.document, "layerVector").GetInnerRML();
        const auto report = ui::element(player.document, "readings").GetInnerRML();
        require(motion.projection && motion.projection->scale.layer == motion.view.layer &&
                    ui::element(player.document, layer).IsClassSet("chosen") && components.contains("X ") &&
                    components.contains("Y ") && components.contains("Z ") && report.contains("Net acceleration") &&
                    report.contains("Mean velocity") && report.contains("Velocity at site"),
                std::format("{} lacks a magnitude or direction", layer));
    }
    player.press("iron");
    player.update();
    player.press("top");
    player.key(SDLK_L);
    const auto& surface = player.update();
    require(surface.selection->depthMeters == 0 && surface.view.layer == engine::planetView::Layer::temperature,
            "return to surface or layer change failed");
}

void checkTime(const Player& player) {
    // Use a buried site so that a moving boundary does not invalidate the occupied cube comparison.
    player.planet.setDepth(250000).value();
    const auto position = player.update().view.selection->positionMeters;
    player.edit("destination", "1");
    player.press("runTo");
    player.update();
    auto& feedback = ui::element(player.document, "feedback");
    require(feedback.IsVisible(true) && feedback.GetInnerRML().contains("ahead") &&
                feedback.GetScrollHeight() <= feedback.GetClientHeight() && player.planet.read().targetStep == 2,
            "earlier target was accepted or its rejection was hidden");
    player.press("one");
    player.waitFor(3);
    player.key(SDLK_1, true);
    require(player.planet.read().targetStep == 3, "auto-repeat requested another step");
    player.press("two");
    player.waitFor(5);
    player.press("two", 2);
    const auto& frame = player.waitFor(5);
    require(frame.view.section && frame.selection->positionMeters == position &&
                ui::element(player.document, "age").GetInnerRML() == "50 s" &&
                frame.status.snapshot->sample->time.elapsedSeconds == 50,
            "jump lost fixed site or time");
    verifyDesktopNeighborhoods(player, frame);
    const auto report = ui::element(player.document, "readings").GetInnerRML();
    require(frame.view.selection->materialOrigin && frame.selection->trackedMaterial &&
                frame.selection->trackedMaterial->point == frame.view.selection->materialOrigin->point &&
                frame.view.selection->materialOrigin->revision == 3 &&
                frame.selection->trackedMaterial->revision == 6 && report.contains("Following volume") &&
                report.contains("Centroid displacement") && report.contains("Volume change") &&
                report.contains("Temperature change"),
            "the inspector lost the selected material history or a measured change");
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
    player.edit("targetStep", "14415511680000001");
    player.key(SDLK_RETURN);
    require(player.planet.read().runIdentity == 1 && player.planet.view().selection->positionMeters == position,
            "invalid restart replaced the planet");
    player.press("cancel");
    require(player.update().inspectorVisible && !player.desktop.setupVisible(), "cancel lost inspector");
    player.edit("destination", "6");
    player.key(SDLK_5);
    require(player.planet.read().targetStep == 5, "typing triggered a shortcut");
    player.key(SDLK_RETURN);
    const auto& end = player.waitFor(6);
    require(end.status.snapshot->sample->time.mode == simulation::time::TimeMode::DeepTime &&
                end.status.snapshot->sample->time.elapsedSeconds == 60 &&
                !ui::element(player.document, "enterDayTime").IsVisible(true) && !player.planet.enterDayTime(),
            "six 10 s steps must remain in Deep Time");
}

} // namespace

bool verifyPlanetDesktop(render::device::GraphicsDevice& graphics, const input::DesktopEventQueue& events) {
    try {
        checkFlightPublication();
        checkFlightSubmission();
        withDesktopPlayer(graphics, events, checkSurfaceFlight);
        withDesktopPlayer(graphics, events, checkStorageWithoutPlanet);
        withDesktopPlayer(graphics, events, verifyDesktopZeroAmplitude);
        withDesktopPlayer(graphics, events, verifyPlanetBoundaries);
        withDesktopPlayer(graphics, events, [](const Player& player) {
            createDesktopPlanet(player);
            checkInputs(player);
            checkSection(player);
            verifyLocalTerrainDesktop(player);
            checkFlightDesktop(player);
            checkTime(player);
            checkStorageReceipts(player);
            checkQuitAfterSave(player);
        });
        return true;
    } catch (const std::exception& failure) {
        std::fprintf(stderr, "[planet-desktop] %s\n", failure.what());
        return false;
    }
}
} // namespace derivean::application::test
