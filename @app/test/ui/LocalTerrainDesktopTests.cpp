#include "ui/LocalTerrainDesktopTests.hpp"

#include "map/MapBoundary.hpp"
#include "map/MapDesktop.hpp"
#include "ui/Player.hpp"
#include "voxel-stream/schema/Frame.hpp"
#include "voxel-view/fn/VoxelView.hpp"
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

bool verifySilhouettePick(const Player& player) {
    namespace voxelView = engine::voxelView;
    using engine::voxelCollision::CollisionStatus;
    waitForLocalTerrain(player);
    const auto& frame = player.update();
    const auto& terrain = localFrame(frame);
    require(terrain.terrain && terrain.terrain->collision, "ready local terrain is missing collision geometry");
    const auto& projection = *terrain.projection;
    const auto* collision = terrain.terrain->collision.get();
    const auto width = projection.widthPixels;
    const auto height = projection.heightPixels;

    // A regular stride can sample the same subpixel phase of a sloping outline in every column.
    // Test adjacent columns for a covered center and an empty top-left corner on the same frame.
    for (auto column = width / 3; column < 2 * width / 3; ++column) {
        for (auto row = height / 4; row < 3 * height / 4; ++row) {
            const auto center = voxelView::pick(voxelView::pixelRay(projection, column, row).value(), collision).matter;
            if (!center.contact) {
                continue;
            }
            const double horizontal = static_cast<double>(column) / width;
            const double vertical = static_cast<double>(row) / height;
            const auto corner =
                voxelView::pick(voxelView::cameraRay(projection, horizontal, vertical).value(), collision);
            if (corner.matter.status != CollisionStatus::clear) {
                // Only the first covered pixel of each column can witness this upper outline.
                break;
            }

            player.click(static_cast<float>(frame.viewport.x) + column, static_cast<float>(frame.viewport.y) + row);
            const auto& picked = localFrame(player.update()).selection;
            require(picked && picked->voxel == center.contact->voxel && picked->face == center.contact->face &&
                        picked->positionMeters == center.contact->positionMeters,
                    std::format("desktop click on silhouette pixel ({}, {}) missed its covered center", column, row));
            const auto currentRay = player.planet.pickLocalTerrain(horizontal, vertical);
            const auto presentedRay = player.planet.pick(horizontal, vertical);
            require(!currentRay && !presentedRay && currentRay.error() == "No visible voxel at that location." &&
                        presentedRay.error() == currentRay.error(),
                    "a continuous local pick at the empty pixel corner did not miss");
            return true;
        }
    }
    return false;
}

void verifyHelpBlocksLocalTerrain(const Player& player) {
    auto& button = ui::element(player.document, "localTerrain");
    const auto offset = button.GetAbsoluteOffset(Rml::BoxArea::Border);
    SDL_Event event{};
    event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    event.button.button = SDL_BUTTON_LEFT;
    event.button.down = true;
    event.button.clicks = 1;
    event.button.x = (offset.x + button.GetOffsetWidth() / 2) / player.density;
    event.button.y = (offset.y + button.GetOffsetHeight() / 2) / player.density;
    player.desktop.handleEvent(event);

    // Input can open the help overlay and release a pressed button before the next layout.
    player.key(SDLK_F1);
    event.type = SDL_EVENT_MOUSE_BUTTON_UP;
    event.button.down = false;
    player.desktop.handleEvent(event);
    const auto& help = player.update();
    require(player.desktop.helpVisible() && !help.localTerrain &&
                !ui::element(player.document, "feedback").IsVisible(true),
            "releasing the local view button after opening help changed the view or showed an error");
    player.key(SDLK_ESCAPE);
    player.update();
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
    const auto picked = player.submit();
    const auto& selected = localFrame(*picked);
    require(selected.selection && selected.reading, "clicking the center of the initial local view missed the surface");
    require(!player.desktop.inspectorVisible(), "voxel selection changed the inspector preference");
    const auto toggleInspector = [&]() {
        player.key(SDLK_I);
        waitForLocalTerrain(player);
        const auto& current = localFrame(player.update());
        require(current.snapshot == selected.snapshot && current.selection && current.reading &&
                    current.selection->voxel == selected.selection->voxel &&
                    current.selection->face == selected.selection->face &&
                    current.selection->positionMeters == selected.selection->positionMeters &&
                    current.selection->hasVerifiedSupport == selected.selection->hasVerifiedSupport &&
                    current.reading->positionMeters == selected.reading->positionMeters,
                "resizing local terrain for the inspector lost or changed the selected voxel face");
    };
    toggleInspector();
    const auto& report = ui::element(player.document, "readings").GetInnerRML();
    require(report.contains("0.125 m") && report.contains("Selected voxel") && report.contains("Unverified") &&
                report.contains("Physical reading at selected face") && report.contains("Signed height") &&
                report.contains("Depth below surface"),
            "inspector omitted voxel identity, physical reading or independent support status");
    require(!ui::element(player.document, "sectionControls").IsVisible(true),
            "section controls appeared in the local view");
    toggleInspector();
    require(!player.desktop.inspectorVisible(), "closing the local inspector failed");
}

} // namespace

void verifyLocalTerrainDesktop(const Player& player) {
    const auto& before = player.update();
    require(before.view.section && before.view.selection && before.inspectorVisible,
            "local terrain check requires a section with a selected site");
    // A later presentation can release the frame. Retain the sample and the view fields compared on return.
    const auto snapshotBefore = before.status.snapshot;
    const auto sectionBefore = *before.view.section;
    const auto positionBefore = before.view.selection->positionMeters;
    const auto layerBefore = before.view.layer;

    player.key(SDLK_I);
    auto resized = player;
    resized.update();
    verifyHelpBlocksLocalTerrain(resized);
    resized.press("localTerrain");
    const auto entry = resized.submit();
    const auto& terrain = localFrame(*entry);
    require(!entry->inspectorVisible && entry->status.snapshot == snapshotBefore &&
                ui::element(player.document, "localTerrainStatus").IsVisible(true) &&
                ui::element(player.document, "localTerrain").GetInnerRML() == "Back to section [Esc]",
            "local terrain changed the sample or hid navigation with the inspector closed");

    verifyInspector(resized);
    resized.size(1080, 675, 2);
    for (unsigned count = 0; count < 4; ++count) {
        resized.key(SDLK_DOWN);
    }
    const auto side = resized.submit();
    const auto& sideTerrain = localFrame(*side);
    const auto outward = world::normalizeVector(
        world::subtractVectors(terrain.focusMeters, entry->status.snapshot->reference.centerOfMassMeters));
    require(std::abs(world::computeDotProduct(sideTerrain.projection->towardCamera, outward)) < 1e-8,
            "four downward arrow steps from the initial orbit did not reach a side view");
    // A ridge can fill the whole viewport along a side ray. Sample a half-turn in 30-degree increments
    // without changing the elevation, site or pixel scale. A successful pick is still mandatory.
    bool picked = verifySilhouettePick(resized);
    for (unsigned heading = 1; !picked && heading < 6; ++heading) {
        resized.key(SDLK_RIGHT);
        resized.key(SDLK_RIGHT);
        const auto& oblique = resized.update();
        const auto& outline = localFrame(oblique);
        require(outline.focusMeters == sideTerrain.focusMeters && outline.spanMeters == sideTerrain.spanMeters &&
                    std::abs(world::computeDotProduct(outline.projection->towardCamera, outward)) < 1e-8 &&
                    outline.projection->towardCamera != sideTerrain.projection->towardCamera,
                "turning to the silhouette changed the focus, scale or side elevation");
        picked = verifySilhouettePick(resized);
    }
    require(picked, "no side view has a pixel with a covered center and empty top-left corner");

    resized.key(SDLK_RIGHT, false, SDL_KMOD_SHIFT);
    const auto& panned = resized.update();
    require(localFrame(panned).focusMeters != sideTerrain.focusMeters, "Shift + Right did not pan");
    for (unsigned count = 0; count < 12; ++count) {
        resized.key(SDLK_PLUS);
    }
    const auto& zoomed = localFrame(resized.update());
    require(zoomed.spanMeters < terrain.spanMeters && zoomed.spanMeters <= 0.25,
            "zoom did not reach the native voxel scale");

    verifyMapReturn(resized);
    verifyMapBoundary();
    resized.key(SDLK_ESCAPE);
    const auto& restored = resized.update();
    require(!restored.localTerrain && restored.view.section && restored.view.selection &&
                restored.view.selection->positionMeters == positionBefore &&
                restored.view.section->right == sectionBefore.right && restored.view.section->up == sectionBefore.up &&
                restored.view.section->offsetMeters == sectionBefore.offsetMeters &&
                restored.view.section->zoom == sectionBefore.zoom && restored.view.layer == layerBefore &&
                restored.status.snapshot == snapshotBefore && !restored.inspectorVisible,
            "Escape did not restore the same section, selection, sample and inspector preference");

    resized.key(SDLK_V);
    require(resized.update().localTerrain != nullptr, "V did not reopen local terrain");
    resized.press("localTerrain");
    require(!resized.update().localTerrain, "the on-screen return did not close local terrain");

    resized.key(SDLK_I);
    resized.size(1440, 900, 2);
}

} // namespace derivean::application::test
