#include "map/MapDesktop.hpp"
#include "map/MapBatch.hpp"
#include "map/MarkerChecks.hpp"
#include "planet/map/fn/MapSurfaceTarget.hpp"
#include "ui/Player.hpp"
#include "voxel-view/fn/VoxelView.hpp"

namespace derivean::application::test {
namespace {
void dispatchKey(const Player& player, SDL_Keycode key = SDLK_TAB) {
    SDL_Event event{};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key.windowID = player.window;
    event.key.scancode = SDL_GetScancodeFromKey(key, nullptr);
    event.key.key = key;
    event.key.down = true;
    player.dispatch(event);
    event.type = SDL_EVENT_KEY_UP;
    event.key.down = false;
    player.dispatch(event);
}

void beginDrag(const Player& player, const SDL_Rect& viewport) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    event.button.windowID = player.window;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.down = true;
    event.button.x = (viewport.x + viewport.w / 2.f) / player.density;
    event.button.y = (viewport.y + viewport.h / 2.f) / player.density;
    player.dispatch(event);
}

void endDrag(const Player& player) {
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_MOTION;
    event.motion.windowID = player.window;
    event.motion.x = 340;
    event.motion.y = 240;
    player.dispatch(event);
    event = {};
    event.type = SDL_EVENT_MOUSE_BUTTON_UP;
    event.button.windowID = player.window;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.x = 340;
    event.button.y = 240;
    player.dispatch(event);
}

void verifyInterruptedPan(const Player& player) {
    const auto before = player.update();
    const auto modifiers = SDL_GetModState();
    SDL_SetModState(SDL_KMOD_SHIFT);
    beginDrag(player, before.viewport);
    SDL_SetModState(modifiers);
    SDL_Event motion{};
    motion.type = SDL_EVENT_MOUSE_MOTION;
    motion.motion.windowID = player.window;
    motion.motion.state = SDL_BUTTON_LMASK;
    motion.motion.x = (before.viewport.x + before.viewport.w / 2.f + 48) / player.density;
    motion.motion.y = (before.viewport.y + before.viewport.h / 2.f) / player.density;
    player.dispatch(motion);
    require(player.planet.localTerrain()->focusMeters != before.localTerrain->focusMeters,
            "Shift + drag did not start a local pan");
    dispatchKey(player);
    const auto map = player.update();
    require(map.mapObserver.has_value(), "a pan prevented map entry");
    player.refocus();
    endDrag(player);
    const auto after = player.update();
    require(after.view.longitudeRadians == map.view.longitudeRadians &&
                after.view.latitudeRadians == map.view.latitudeRadians,
            "motion after a focus change rotated the map");
    dispatchKey(player);
    const auto returned = player.update();
    require(returned.localTerrain && returned.localTerrain->focusMeters == before.localTerrain->focusMeters,
            "a pan without a submission replaced the camera on return");
}

void verifyHeldControl(const Player& player, const char* identifier, SDL_Keycode key, bool drawBeforeRelease) {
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
    player.dispatch(event);
    if (key == SDLK_UNKNOWN) {
        player.planet.toggleMap().value();
    } else {
        dispatchKey(player, key);
    }
    const auto returned = player.planet.localTerrain();
    require(returned != nullptr, "keyboard did not close the map while a control was held");
    if (drawBeforeRelease) {
        player.update();
    }
    event.type = SDL_EVENT_MOUSE_BUTTON_UP;
    event.button.down = false;
    player.dispatch(event);
    const auto& frame = player.update();
    require(frame.localTerrain && frame.localTerrain->spanMeters == returned->spanMeters &&
                frame.localTerrain->projection == returned->projection,
            std::format("release on {} after {} (intermediate draw {}) escaped the map", identifier,
                        SDL_GetKeyName(key), drawBeforeRelease));
    if (key == SDLK_UNKNOWN) {
        player.planet.toggleMap().value();
    } else {
        dispatchKey(player);
    }
    require(player.update().mapObserver.has_value(), "map did not reopen after a held control");
}

void verifyTransitions(const Player& player, const engine::planetView::Ray& observer) {
    for (const auto key : {SDLK_ESCAPE, SDLK_V, SDLK_TAB, SDLK_UNKNOWN}) {
        for (const auto* identifier : {"localTerrain", "zoomIn", "zoomOut"}) {
            for (const bool draw : {false, true}) {
                verifyHeldControl(player, identifier, key, draw);
            }
        }
    }
    dispatchKey(player);
    // Both halves of this click arrive over the previous layout, before any local image has been submitted.
    player.press("localTerrain");
    require(player.planet.localTerrainActive(), "a complete click on stale Return closed the local camera");
    dispatchKey(player);
    dispatchKey(player);
    dispatchKey(player);
    const auto& reopened = player.update();
    require(reopened.mapObserver && reopened.mapObserver->originMeters == observer.originMeters &&
                reopened.mapObserver->direction == observer.direction &&
                !ui::element(player.document, "feedback").IsVisible(true),
            "two distinct Tab events before draw did not reopen the map on the same observer");
}

void checkFocus(const Player& player) {
    player.edit("destination", "7");
    auto* context = player.document.GetContext();
    auto& destination = ui::field(player.document, "destination");
    require(context->GetFocusElement() == &destination, "destination did not receive focus");
    dispatchKey(player);
    require(context->GetFocusElement() != &destination && destination.GetValue() == "7" && !player.planet.mapActive(),
            "Tab did not leave the editor or opened the map while editing");
    player.key(SDLK_F1);
    player.update();
    dispatchKey(player);
    require(!player.planet.mapActive() && context->GetFocusElement() == &ui::element(player.document, "closeHelp"),
            "map stole Tab from Help");
    player.key(SDLK_ESCAPE);
    player.update();
    player.key(SDLK_N);
    player.update();
    dispatchKey(player);
    require(player.desktop.setupVisible() && !player.planet.mapActive(), "map stole Tab from planet setup");
    player.key(SDLK_ESCAPE);
    player.update();
    player.refocus();
}
} // namespace

void verifyMapReturn(const Player& player) {
    checkFocus(player);
    verifyQueuedNavigation(player);
    verifyInterruptedPan(player);
    ui::field(player.document, "depth").SetValue("217");
    const auto before = player.update();
    const auto observer = engine::voxelView::cameraRay(*before.localTerrain->projection, 0.5, 0.5).value();
    beginDrag(player, before.viewport);
    dispatchKey(player);
    const auto map = player.update();
    require(player.planet.mapActive() && !map.localTerrain && map.projection && !map.view.section &&
                map.status.snapshot == before.status.snapshot,
            "Tab from a local camera did not open the same committed planet as a globe");
    require(map.mapObserver && map.mapObserver->originMeters == observer.originMeters &&
                map.mapObserver->direction == observer.direction && !player.planet.panLocalTerrain(1, 1) &&
                !player.planet.enterLocalTerrain(),
            "map exposed the wrong eye or allowed a local camera edit");
    verifyObserverProjection(planetSource(*map.status.snapshot));
    endDrag(player);
    player.key(SDLK_TAB, true);
    const auto& stable = player.update();
    require(stable.mapObserver && stable.view.longitudeRadians == map.view.longitudeRadians &&
                stable.view.latitudeRadians == map.view.latitudeRadians,
            "a drag or a repeat leaked into the map");
    auto& marker = ui::element(player.document, "observer");
    const auto location = marker.GetAbsoluteOffset(Rml::BoxArea::Border);
    require(marker.IsVisible(true) && ui::element(player.document, "heading").IsVisible(true) &&
                std::abs(location.x + marker.GetOffsetWidth() / 2 - map.viewport.w / 2.0) <= 1 &&
                std::abs(location.y + marker.GetOffsetHeight() / 2 - map.viewport.y - map.viewport.h / 2.0) <= 1,
            "observer ring is not centered on the submitted viewport");
    verifyTransitions(player, *map.mapObserver);
    beginDrag(player, map.viewport);
    endDrag(player);
    const auto turned = player.update();
    require(turned.view.longitudeRadians != map.view.longitudeRadians, "map drag did not rotate the globe");
    player.click(turned.viewport.w / 2.f, turned.viewport.y + turned.viewport.h / 2.f);
    const auto picked = player.update();
    require(picked.inspectorVisible && picked.selection && requestMapSurfaceTarget(picked, player.planet.read()),
            "globe click did not supply an inspected surface");
    player.key(SDLK_S);
    player.key(SDLK_L);
    player.key(SDLK_PLUS);
    const auto cut = player.update();
    require(cut.view.section && !marker.IsVisible(true) && !requestMapSurfaceTarget(cut, player.planet.read()),
            "a section created a target or included the globe marker");
    player.edit("depth", "13");
    dispatchKey(player);
    require(player.planet.mapActive() && ui::field(player.document, "depth").GetValue() == "13" &&
                player.document.GetContext()->GetFocusElement() != &ui::field(player.document, "depth") &&
                player.planet.view().selection->positionMeters == cut.selection->positionMeters,
            "Tab in a map editor applied a depth or closed the map");
    beginDrag(player, cut.viewport);
    dispatchKey(player);
    endDrag(player);
    const auto returned = player.update();
    require(returned.localTerrain && returned.localTerrain->projection == before.localTerrain->projection &&
                returned.localTerrain->focusMeters == before.localTerrain->focusMeters &&
                returned.localTerrain->spanMeters == before.localTerrain->spanMeters &&
                returned.status.snapshot == before.status.snapshot &&
                returned.inspectorVisible == before.inspectorVisible &&
                ui::field(player.document, "depth").GetValue() == "217" &&
                !ui::element(player.document, "mapOverlay").IsVisible(true),
            "Tab changed the camera, frame, inspector or sample");
    dispatchKey(player);
    const auto again = player.update();
    require(again.view.section && again.view.section->zoom == cut.view.section->zoom &&
                again.view.section->right == cut.view.section->right && again.view.layer == cut.view.layer &&
                ui::field(player.document, "depth").GetValue() == "13" &&
                again.selection->positionMeters == cut.selection->positionMeters && again.inspectorVisible,
            "second map visit lost the cut, zoom, layer, inspector or selected site");
    player.press("localTerrain");
    require(player.update().localTerrain != nullptr && ui::field(player.document, "depth").GetValue() == "217",
            "on-screen return did not resume the local camera or its depth text");
    verifyDepthReset(player);
}
} // namespace derivean::application::test
