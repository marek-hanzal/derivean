#include "ui/PlanetStoragePresentationTests.hpp"
#include "desktop/fn/HandleDesktopEvents.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include "ui/Player.hpp"
#include "ui/fn/SaveBeforeQuit.hpp"
#include "ui/planet/fn/PlanetForm.hpp"
#include <array>

namespace derivean::application::test {
namespace {
using engine::planetRun::Revision;
using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

struct QueuedKeys {
    std::array<SDL_Keycode, 2> keys;
    std::size_t next = 0;

    bool poll(SDL_Event& event) {
        if (next == keys.size()) {
            return false;
        }
        event.type = SDL_EVENT_KEY_DOWN;
        event.key.key = keys[next++];
        return true;
    }
};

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

    using namespace engine::planetRun;
    const Configuration configuration{43, 0, 8, 0, 0};
    engine::WorkQueue workers;
    const auto snapshot = PlanetModel::initialize(configuration, 7, {}, workers).value();
    const auto archive = engine::planetRestoration::encode({7, configuration, 0, Phase::paused, {}, snapshot}).value();
    frame.status = engine::planetRestoration::decode(archive, 1).value();
    frame.storageOperation = Operation{2, OperationKind::load, OperationPhase::succeeded, frame.status.origin, {}};
    ui::field(player.document, "seed").SetValue("123");
    ui::field(player.document, "mixingAmplitude").SetValue("0.025");
    present(player, frame);
    require(!player.desktop.setupVisible() && ui::readForm(player.document) == configuration &&
                ui::element(player.document, "identity").GetInnerRML().contains("Seed 43") &&
                ui::element(player.document, "identity").GetInnerRML().contains("200 active volumes") &&
                ui::element(player.document, "phase").GetInnerRML() == "Paused" &&
                notice.GetInnerRML().starts_with("Loaded step 0 / 8 · Deep Time · Revision "),
            "successful startup load left the opening form active or displayed an incorrect loaded state");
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

    PlanetFrame replacement;
    replacement.status.runIdentity = frame.status.runIdentity + 1;
    replacement.status.phase = engine::planetRun::Phase::initializing;
    replacement.storageOperation = frame.storageOperation;
    present(player, replacement);
    require(notice.GetInnerRML() == "Saved previous planet · Step 5 / 8 · Deep Time · Revision 5",
            "the save receipt appeared to describe the newly created planet");
    player.update();

    player.key(SDLK_N);
    player.update();
    ui::field(player.document, "depth").SetValue("3000");
    ui::field(player.document, "seed").SetValue("123");
    ui::field(player.document, "mixingAmplitude").SetValue("0.025");
    frame.status.runIdentity += 1;
    frame.status.configuration = {43, 0, 8, 3, 0.125};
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
                ui::element(player.document, "identity").GetInnerRML().contains("200 active volumes") &&
                ui::field(player.document, "depth").GetValue().empty() &&
                ui::element(player.document, "readings").GetInnerRML().contains("Click the planet") &&
                ui::element(player.document, "runDetails").GetInnerRML().contains("Run 9 · Revision 17") &&
                notice.GetInnerRML() == "Loaded step 8 / 8 · Day Time · Revision 17",
            "the load left old setup values or selection, or lost its source boundary");

    replacement.status.runIdentity = frame.status.runIdentity + 1;
    replacement.storageOperation = frame.storageOperation;
    present(player, replacement);
    require(!notice.IsVisible(true), "an earlier load receipt stayed visible on a new planet");
}

void checkQuitAfterSave(const Player& player) {
    ui::SaveBeforeQuit quit;
    std::optional<Operation> operation{Operation{1, OperationKind::save, OperationPhase::pending, {}, {}}};
    require(!ui::allowQuit(quit, operation) && !ui::allowDeferredQuit(quit, operation) &&
                !ui::needsQuitFailurePresentation(quit, operation),
            "a pending save allowed quit or called for a save error window");
    operation->phase = OperationPhase::succeeded;
    require(ui::allowDeferredQuit(quit, operation) && ui::holdsStorageForQuit(quit) &&
                !ui::needsQuitFailurePresentation(quit, operation),
            "a successful write held quit or called for a save error window");
    quit = {};

    operation->number = 2;
    operation->phase = OperationPhase::pending;
    require(!ui::allowQuit(quit, operation), "quit did not defer on a second save");
    operation->phase = OperationPhase::failed;
    require(!ui::allowDeferredQuit(quit, operation) && !ui::allowQuit(quit, operation),
            "a failed write released quit before its error reached the window");
    require(ui::holdsStorageForQuit(quit) && ui::needsQuitFailurePresentation(quit, operation),
            "the failed save was released or could not ask the window to present it");
    ui::acknowledgeSaveFailure(quit, operation->number - 1);
    require(ui::holdsStorageForQuit(quit), "presenting another failure released the saved operation");
    ui::acknowledgeSaveFailure(quit, operation->number);
    require(!ui::holdsStorageForQuit(quit) && !ui::allowDeferredQuit(quit, operation) &&
                !ui::needsQuitFailurePresentation(quit, operation) && ui::allowQuit(quit, operation),
            "a presented failure must require a new quit request without raising the window again");
    operation->number = 3;
    require(!ui::allowQuit(quit, operation), "an earlier failure authorized an unseen failure");
    operation->kind = OperationKind::load;
    ui::SaveBeforeQuit unrelatedLoad;
    require(ui::allowQuit(unrelatedLoad, operation), "load failure changed normal quit behavior");

    ui::SaveBeforeQuit interruptedQuit;
    operation = Operation{4, OperationKind::save, OperationPhase::pending, {}, {}};
    require(!ui::allowQuit(interruptedQuit, operation), "a pending save allowed immediate quit");
    operation = Operation{5, OperationKind::load, OperationPhase::pending, {}, {}};
    require(!ui::allowDeferredQuit(interruptedQuit, operation) && !ui::allowQuit(interruptedQuit, operation),
            "a later load erased the unseen outcome of the save that held quit");

    player.update();
    player.refocus();
    // The test controller never prepares player storage. F5 thus fails before the worker can write.
    QueuedKeys saveThenQuit{{SDLK_F5, SDLK_ESCAPE}};
    require(handleDesktopEvents(saveThenQuit, player.desktop) && saveThenQuit.next == 2 && player.desktop.running() &&
                player.desktop.quitFailureNeedsPresentation(),
            "F5 followed by Escape failed to hold quit for the save refusal");
    player.press("quit");
    require(player.desktop.running(), "Quit closed the window after an immediate F5 refusal");
    SDL_Event event{};
    event.type = SDL_EVENT_WINDOW_CLOSE_REQUESTED;
    player.desktop.handleEvent(event);
    event.type = SDL_EVENT_QUIT;
    player.desktop.handleEvent(event);
    auto& notice = ui::element(player.document, "storageNotice");
    const auto& frame = player.update();
    const auto blockedSave = player.planet.savePlanet("another-save");
    const auto blockedLoad = player.planet.loadPlanet("another-load");
    require(!blockedSave && !blockedLoad && blockedSave.error().contains("Wait for the save result") &&
                blockedLoad.error() == blockedSave.error(),
            "another storage request could replace the save result before the error was presented");
    require(player.desktop.running() && notice.IsVisible(true) && notice.IsClassSet("error") &&
                notice.GetInnerRML().contains("Planet storage is unavailable"),
            "native close prevented an immediate save refusal from reaching the window");
    player.key(SDLK_ESCAPE);
    require(player.desktop.running(), "updating the layout counted as presenting the save refusal");
    (void)player.desktop.windowFramePresented(frame);
    const auto releasedLoad = player.planet.loadPlanet("another-load");
    require(!releasedLoad && releasedLoad.error() == "Planet storage is unavailable",
            "presenting the failure did not restore storage commands");
    require(player.desktop.running(), "presenting the refusal closed the window without a new quit request");
    require(!player.desktop.quitFailureNeedsPresentation(), "a presented refusal still asked to raise the window");
    QueuedKeys quitThenSave{{SDLK_ESCAPE, SDLK_F5}};
    require(handleDesktopEvents(quitThenSave, player.desktop) && quitThenSave.next == 1 && !player.desktop.running(),
            "Escape failed to quit or processed the later F5 in the same event batch");
}
} // namespace derivean::application::test
