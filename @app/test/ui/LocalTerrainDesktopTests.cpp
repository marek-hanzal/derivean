#include "ui/LocalTerrainDesktopTests.hpp"

#include "ui/Player.hpp"
#include "voxel-view/schema/Projection.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include <cmath>

namespace derivean::application::test {
namespace {

const LocalTerrainFrame& localFrame(const PlanetFrame& frame) {
    require(frame.localTerrain && frame.localTerrain->projection, "local mode has no camera projection");
    return *frame.localTerrain;
}

void waitForLocalTerrain(const Player& player) {
    const auto deadline = SDL_GetTicks() + 30000;
    while (SDL_GetTicks() < deadline) {
        const auto& terrain = localFrame(player.update());
        require(terrain.phase != LocalTerrainPhase::failed, terrain.error);
        if (terrain.phase == LocalTerrainPhase::ready) {
            return;
        }
        SDL_Delay(2);
    }
    throw std::runtime_error("local terrain did not become ready");
}

void verifyInspector(const Player& player) {
    waitForLocalTerrain(player);
    auto& status = ui::element(player.document, "localTerrainStatus");
    require(status.IsVisible(true) && status.GetInnerRML().contains("0.125 m voxels · Esc to return") &&
                status.GetScrollWidth() <= status.GetClientWidth() &&
                status.GetScrollHeight() <= status.GetClientHeight(),
            "the local status clipped the voxel scale or return hint");
    const auto viewport = player.desktop.planetViewport();
    player.click(viewport.x + viewport.w / 2.0f, viewport.y + viewport.h / 2.0f);
    const auto& selected = localFrame(player.update());
    require(selected.selection && selected.reading, "clicking the center of the initial local view missed the surface");
    require(!player.desktop.inspectorVisible(), "voxel selection changed the inspector preference");
    player.key(SDLK_I);
    player.update();
    const auto& report = ui::element(player.document, "readings").GetInnerRML();
    require(report.contains("0.125 m") && report.contains("Selected voxel") && report.contains("Unverified") &&
                report.contains("Physical reading at selected face") && report.contains("Signed height") &&
                report.contains("Depth below surface"),
            "inspector omitted voxel identity, physical reading or independent support status");
    require(!ui::element(player.document, "sectionControls").IsVisible(true),
            "section controls appeared in the local view");
    player.key(SDLK_I);
    player.update();
}

} // namespace

void verifyLocalTerrainDesktop(const Player& player) {
    const auto before = player.update();
    require(before.view.section && before.view.selection && before.inspectorVisible,
            "local terrain check requires a section with a selected site");

    player.key(SDLK_I);
    auto resized = player;
    resized.update();
    resized.press("localTerrain");
    const auto entry = resized.update();
    const auto& terrain = localFrame(entry);
    require(!entry.inspectorVisible && entry.status.snapshot == before.status.snapshot &&
                ui::element(player.document, "localTerrainStatus").IsVisible(true) &&
                ui::element(player.document, "localTerrain").GetInnerRML() == "Back to section [Esc]",
            "local terrain changed the sample or hid navigation with the inspector closed");

    verifyInspector(resized);
    resized.size(1080, 675, 2);
    for (unsigned count = 0; count < 4; ++count) {
        resized.key(SDLK_DOWN);
    }
    const auto side = resized.update();
    const auto& sideTerrain = localFrame(side);
    const auto outward = world::normalizeVector(
        world::subtractVectors(terrain.focusMeters, entry.status.snapshot->reference.centerOfMassMeters));
    require(std::abs(world::computeDotProduct(sideTerrain.projection->towardCamera, outward)) < 1e-8,
            "four downward arrow steps from the initial orbit did not reach a side view");

    resized.key(SDLK_RIGHT, false, SDL_KMOD_SHIFT);
    const auto panned = resized.update();
    require(localFrame(panned).focusMeters != sideTerrain.focusMeters, "Shift + Right did not pan");
    for (unsigned count = 0; count < 12; ++count) {
        resized.key(SDLK_PLUS);
    }
    const auto& zoomed = localFrame(resized.update());
    require(zoomed.spanMeters < terrain.spanMeters && zoomed.spanMeters <= 0.25,
            "zoom did not reach the native voxel scale");

    resized.key(SDLK_ESCAPE);
    const auto restored = resized.update();
    require(!restored.localTerrain && restored.view.section && restored.view.selection &&
                restored.view.selection->positionMeters == before.view.selection->positionMeters &&
                restored.view.section->right == before.view.section->right &&
                restored.view.section->up == before.view.section->up &&
                restored.view.section->offsetMeters == before.view.section->offsetMeters &&
                restored.view.section->zoom == before.view.section->zoom && restored.view.layer == before.view.layer &&
                restored.status.snapshot == before.status.snapshot && !restored.inspectorVisible,
            "Escape did not restore the same section, selection, sample and inspector preference");

    resized.key(SDLK_V);
    require(resized.update().localTerrain != nullptr, "V did not reopen local terrain");
    resized.press("localTerrain");
    require(!resized.update().localTerrain, "the on-screen return did not close local terrain");

    resized.key(SDLK_I);
    resized.size(1440, 900, 2);
}

} // namespace derivean::application::test
