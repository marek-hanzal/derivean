#include "map/MapBatch.hpp"
#include "ui/Player.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <algorithm>

namespace derivean::application::test {
namespace {
void finishGuidePan(const Player& player, bool drawAfterEscape, bool drawAfterReturn) {
    const double originalSpanMeters = player.planet.localTerrain()->spanMeters;
    player.planet.zoomLocalTerrain(originalSpanMeters / 2).value();
    const auto before = player.submit();
    player.key(SDLK_PLUS);
    player.key(SDLK_TAB);
    player.key(SDLK_F1);
    const auto identity = before->status.runIdentity;
    require(player.desktop.helpVisible(identity) && !player.desktop.helpVisible(identity + 1),
            "Tab followed by F1 lost the guide's run identity");
    const auto& guide = player.update();
    require(guide.mapObserver && guide.viewport.w < before->viewport.w &&
                guide.viewport.w == player.desktop.planetViewport().w,
            "the first map projection did not reserve space for the guide");
    player.key(SDLK_ESCAPE);
    if (drawAfterEscape) {
        player.update();
    }
    player.key(SDLK_TAB);
    if (drawAfterReturn) {
        player.update();
    }
    player.key(SDLK_RIGHT, false, SDL_KMOD_SHIFT);
    const auto& panned = player.update();
    const double pixels = std::min(before->viewport.w, before->viewport.h) / 8.0;
    const auto expected =
        engine::voxelView::pan(*before->localCamera, pixels * before->localTerrain->projection->metersPerPixel, 0)
            .value();
    require(panned.localCamera.has_value(), "pan did not return to the local view");
    require(panned.localCamera->focusOffsetMeters == expected.focusOffsetMeters,
            std::format("Shift + Right after Escape and Tab, draws {} and {}, used {} m instead of {} m",
                        drawAfterEscape, drawAfterReturn,
                        world::computeVectorLength(world::subtractVectors(panned.localCamera->focusOffsetMeters,
                                                                          before->localCamera->focusOffsetMeters)),
                        pixels * before->localTerrain->projection->metersPerPixel));
    player.key(SDLK_LEFT, false, SDL_KMOD_SHIFT);
    player.planet.zoomLocalTerrain(2 / originalSpanMeters).value();
    player.update();
}

void verifyInspectorSwitch(const Player& player, bool draw) {
    player.key(SDLK_TAB);
    player.update();
    player.key(SDLK_I);
    require(player.update().inspectorVisible, "map inspector did not open");
    player.key(SDLK_TAB);
    if (draw) {
        player.update();
    }
    player.key(SDLK_I);
    require(player.update().inspectorVisible, "Tab then I did not open the local inspector");
    player.key(SDLK_I);
    require(!player.update().inspectorVisible, "local inspector did not close");
    player.key(SDLK_TAB);
    if (draw) {
        player.update();
    }
    player.key(SDLK_I);
    require(!player.update().inspectorVisible, "Tab then I did not close the map inspector");
    player.key(SDLK_TAB);
    player.update();
}

void verifyGuideClick(const Player& player, bool draw) {
    auto event = mapButtonDown(player, "zoomIn");
    player.key(SDLK_TAB);
    player.key(SDLK_F1);
    const auto zoom = player.planet.view().zoom;
    if (draw) {
        player.update();
    }
    player.dispatch(event);
    event.type = SDL_EVENT_MOUSE_BUTTON_UP;
    event.button.down = false;
    player.dispatch(event);
    require(player.update().view.zoom == zoom, "Tab then F1 let zoom through the guide");
    player.press("closeHelp");
    require(player.update().mapObserver && !player.desktop.helpVisible(), "the submitted guide did not close");
    player.key(SDLK_TAB);
    player.update();
}
} // namespace

SDL_Event mapButtonDown(const Player& player, const char* identifier) {
    auto& button = ui::element(player.document, identifier);
    const auto offset = button.GetAbsoluteOffset(Rml::BoxArea::Border);
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    event.button.windowID = player.window;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.clicks = 1;
    event.button.down = true;
    event.button.x = (offset.x + button.GetOffsetWidth() / 2) / player.density;
    event.button.y = (offset.y + button.GetOffsetHeight() / 2) / player.density;
    return event;
}

void verifyQueuedNavigation(const Player& player) {
    auto resized = player;
    resized.size(1440, 900, 2);
    for (const bool draw : {true, false}) {
        for (const bool drawAfterReturn : {true, false}) {
            finishGuidePan(resized, draw, drawAfterReturn);
        }
        verifyGuideClick(resized, draw);
        verifyInspectorSwitch(resized, draw);
    }
    resized.size(1080, 675, 2);
}

void verifyDepthReset(const Player& player) {
    auto& depth = ui::field(player.document, "depth");
    const auto old = player.submit();
    const auto moved = world::addVectors(old->localCamera->surfaceMeters, {1, 0, 0});
    player.planet.enterLocalTerrain(moved).value();
    const auto& visit = player.update();
    require(visit.status.runIdentity == old->status.runIdentity && visit.localTerrain &&
                visit.localTerrain->selectionIdentity != old->localTerrain->selectionIdentity &&
                depth.GetValue() == "217",
            "a new visit overwrote the underlying globe depth");
    player.key(SDLK_TAB);
    require(player.update().mapObserver && depth.GetValue().empty(), "a second location retained map depth");
    depth.SetValue("82");
    player.key(SDLK_TAB);
    require(player.update().localTerrain && depth.GetValue() == "217", "section depth lost on return");
    player.desktop.updatePlanet({});
    require(player.document.GetContext()->Update() && !ui::element(player.document, "mapOverlay").IsVisible(true) &&
                depth.GetValue().empty(),
            "a desktop without a run exposed the map overlay or the previous depth");
    player.update();
    player.key(SDLK_TAB);
    require(player.update().mapObserver && depth.GetValue().empty(), "a replacement run retained map depth");
    player.key(SDLK_TAB);
    require(player.update().localTerrain && depth.GetValue().empty(), "a replacement run retained section depth");
}
} // namespace derivean::application::test
