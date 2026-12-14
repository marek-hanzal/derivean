#include "map/MapBatch.hpp"
#include "ui/Player.hpp"
#include "voxel-view/fn/VoxelView.hpp"
#include <algorithm>

namespace derivean::application::test {
void verifyQueuedNavigation(const Player& player) {
    player.key(SDLK_MINUS);
    const auto before = player.update();
    player.key(SDLK_PLUS);
    player.key(SDLK_TAB);
    player.key(SDLK_F1);
    const auto identity = before.status.runIdentity;
    require(player.desktop.helpVisible(identity) && !player.desktop.helpVisible(identity + 1),
            "Tab followed by F1 lost the guide's run identity");
    const auto guide = player.update();
    require(guide.mapObserver && guide.viewport.w < before.viewport.w &&
                guide.viewport.w == player.desktop.planetViewport().w,
            "the first map projection did not reserve space for the guide");
    player.key(SDLK_ESCAPE);
    player.update();
    player.key(SDLK_TAB);
    player.key(SDLK_RIGHT, false, SDL_KMOD_SHIFT);
    const auto panned = player.update();
    const double pixels = std::min(before.viewport.w, before.viewport.h) / 8.0;
    const auto expected =
        engine::voxelView::pan(*before.localCamera, pixels * before.localTerrain->projection->metersPerPixel, 0)
            .value();
    require(panned.localCamera && panned.localCamera->focusOffsetMeters == expected.focusOffsetMeters,
            "queued Shift + Right used the unsubmitted zoom after Tab");
    player.key(SDLK_LEFT, false, SDL_KMOD_SHIFT);
    player.key(SDLK_PLUS);
    player.update();
}

void verifyDepthReset(const Player& player) {
    const auto& depth = ui::field(player.document, "depth");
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
