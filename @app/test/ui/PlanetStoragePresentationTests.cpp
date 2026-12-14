#include "ui/PlanetStoragePresentationTests.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "ui/Player.hpp"
#include "ui/planet/fn/PlanetForm.hpp"

namespace derivean::application::test {
namespace {
using engine::planetRun::Revision;
using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

void present(const Player& player, const PlanetFrame& frame) {
    player.desktop.updatePlanet(frame);
    require(player.document.GetContext()->Update(), "storage layout failed");
}
} // namespace

void checkStorageWithoutPlanet(const Player& player) {
    auto frame = player.update();
    auto& load = ui::element(player.document, "loadPlanet");
    auto& notice = ui::element(player.document, "storageNotice");
    require(player.desktop.setupVisible() && load.IsVisible(true) && !load.IsClassSet("inactive") &&
                !ui::element(player.document, "savePlanet").IsVisible(true) && !notice.IsVisible(true),
            "load unavailable from the opening form");

    frame.storageOperation = Operation{1, OperationKind::load, OperationPhase::pending, {}, {}};
    present(player, frame);
    require(notice.IsVisible(true) && notice.GetInnerRML().contains("Loading planet") && load.IsClassSet("inactive"),
            "missing load progress before world creation");

    frame.storageOperation->phase = OperationPhase::failed;
    frame.storageOperation->error = "Save file <missing>.";
    present(player, frame);
    require(player.desktop.setupVisible() && !frame.status.runIdentity && !load.IsClassSet("inactive") &&
                notice.IsVisible(true) && notice.IsClassSet("error") &&
                notice.GetInnerRML().contains("&lt;missing&gt;"),
            "failed load hid the setup form, valid retry, or escaped error");
    player.update();
}

void checkStorageReceipts(const Player& player) {
    auto frame = player.update();
    auto& notice = ui::element(player.document, "storageNotice");
    auto& save = ui::element(player.document, "savePlanet");
    auto& load = ui::element(player.document, "loadPlanet");
    const auto savedBoundary = simulation::time::deepTimeBoundary(5, 8).value();
    const Revision saved{frame.status.runIdentity, 5, savedBoundary};
    frame.storageOperation = Operation{2, OperationKind::save, OperationPhase::pending, saved, {}};
    present(player, frame);
    require(save.IsVisible(true) && save.IsClassSet("inactive") && load.IsClassSet("inactive") &&
                notice.GetInnerRML().contains("Saving planet"),
            "the UI confirmed a pending save or accepted another storage command");

    frame.storageOperation->phase = OperationPhase::succeeded;
    present(player, frame);
    require(notice.GetInnerRML() == "Saved step 5 / 8 · Deep Time · Revision 5" && !notice.IsClassSet("error") &&
                !save.IsClassSet("inactive") && !load.IsClassSet("inactive"),
            "the save receipt used the live step instead of the completed write boundary");
    const auto bounds = notice.GetAbsoluteOffset(Rml::BoxArea::Border);
    require(bounds.x >= 0 && bounds.y >= 0 && bounds.x + notice.GetOffsetWidth() <= player.desktop.widthPixels() &&
                bounds.y + notice.GetOffsetHeight() <= 64 * player.density &&
                notice.GetScrollHeight() <= notice.GetClientHeight(),
            std::format("save receipt at ({}, {}), {} × {} pixels, scroll height {} and client height {}", bounds.x,
                        bounds.y, notice.GetOffsetWidth(), notice.GetOffsetHeight(), notice.GetScrollHeight(),
                        notice.GetClientHeight()));

    player.key(SDLK_N);
    player.update();
    ui::field(player.document, "depth").SetValue("3000");
    ui::field(player.document, "seed").SetValue("123");
    frame.status.runIdentity += 1;
    frame.status.configuration = {43, 0, 8, 3};
    const Revision loaded{9, 17, frame.status.snapshot->sample->time};
    frame.status.origin = loaded;
    frame.storageOperation = Operation{3, OperationKind::load, OperationPhase::succeeded, loaded, {}};
    frame.view.selection.reset();
    frame.view.section.reset();
    frame.selection.reset();
    frame.projection.reset();
    present(player, frame);

    require(!player.desktop.setupVisible() && ui::readForm(player.document) == frame.status.configuration &&
                ui::element(player.document, "identity").GetInnerRML().contains("Seed 43") &&
                ui::field(player.document, "depth").GetValue().empty() &&
                ui::element(player.document, "readings").GetInnerRML().contains("Click the planet") &&
                ui::element(player.document, "runDetails").GetInnerRML().contains("Run 9 · Revision 17") &&
                notice.GetInnerRML() == "Loaded step 8 / 8 · Day Time · Revision 17",
            "the load left old setup values or selection, or lost its source boundary");
}
} // namespace derivean::application::test
