#include "planet/service/PlanetControl.hpp"
#include "ui/fn/SaveBeforeQuit.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {
namespace {

using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

void showStorageNotice(Rml::ElementDocument& document, const std::string& message, bool error = false) {
    element(document, "storageNotice").SetClass("error", error);
    label(document, "storageNotice", message);
    show(document, "storageNotice", !message.empty());
}

std::string pendingMessage(OperationKind kind, bool previousPlanet = false) {
    return std::format("{} {}…", kind == OperationKind::save ? "Saving" : "Loading",
                       previousPlanet ? "previous planet" : "planet");
}

std::string failureMessage(OperationKind kind, std::string_view error, bool previousPlanet = false) {
    return std::format("Could not {} {}. {}", kind == OperationKind::save ? "save" : "load",
                       previousPlanet ? "previous planet" : "planet", error);
}

} // namespace

void DiagnosticHud::requestQuit() {
    const auto status = planet_ ? planet_->readWithStorage() : PlanetControl::StorageStatus{};
    if (allowQuit(saveBeforeQuit_, status.operation)) {
        running_ = false;
        return;
    }
    if (planet_) {
        planet_->holdStorageForQuit(true);
    }
    updateStorageButtons(false);
    if (saveBeforeQuit_.rejection == SaveBeforeQuit::Rejection::none && status.operation &&
        needsQuitFailurePresentation(saveBeforeQuit_, status.operation)) {
        const auto& revision = status.operation->revision;
        showStorageFailure(*status.operation, revision && revision->runIdentity != status.run.runIdentity);
    }
}

void DiagnosticHud::pollQuitAfterSave() {
    if (saveBeforeQuit_.deferredOperation && allowDeferredQuit(saveBeforeQuit_, planet_->readWithStorage().operation)) {
        running_ = false;
    }
}

bool DiagnosticHud::quitFailureNeedsPresentation() const {
    const auto operation = saveBeforeQuit_.deferredOperation ? planet_->readWithStorage().operation : std::nullopt;
    return needsQuitFailurePresentation(saveBeforeQuit_, operation);
}

bool DiagnosticHud::windowFramePresented(const PlanetFrame& frame) {
    const bool held = holdsStorageForQuit(saveBeforeQuit_);
    if (saveBeforeQuit_.rejection != SaveBeforeQuit::Rejection::none) {
        saveBeforeQuit_.rejection = SaveBeforeQuit::Rejection::none;
    } else if (saveFailureInNotice_) {
        acknowledgeSaveFailure(saveBeforeQuit_, *saveFailureInNotice_);
    }
    if (!held || holdsStorageForQuit(saveBeforeQuit_)) {
        return false;
    }
    if (planet_) {
        planet_->holdStorageForQuit(false);
    }
    updateStorage(frame, false);
    return true;
}

void DiagnosticHud::updateStorageButtons(bool pending) {
    const bool blocked = pending || holdsStorageForQuit(saveBeforeQuit_);
    element(*document_, "savePlanet").SetClass("inactive", blocked || !globeAvailable_);
    element(*document_, "loadPlanet").SetClass("inactive", blocked);
}

void DiagnosticHud::requestStorage(OperationKind kind) {
    const bool saving = kind == OperationKind::save;
    auto& button = element(*document_, saving ? "savePlanet" : "loadPlanet");
    if (!planet_ || !button.IsVisible(true) || button.IsClassSet("inactive") || holdsStorageForQuit(saveBeforeQuit_)) {
        return;
    }
    const auto request = saving ? planet_->savePlanet() : planet_->loadPlanet();
    saveFailureInNotice_.reset();
    if (!request) {
        if (saving) {
            saveBeforeQuit_.rejection = SaveBeforeQuit::Rejection::awaitingPresentation;
            planet_->holdStorageForQuit(true);
            updateStorageButtons(false);
        }
        showStorageNotice(*document_, failureMessage(kind, request.error()), true);
        return;
    }
    document_->Focus();
    updateStorageButtons(true);
    showStorageNotice(*document_, pendingMessage(kind));
}

void DiagnosticHud::showStorageFailure(const Operation& operation, bool previousPlanet) {
    if (operation.kind == OperationKind::save) {
        saveFailureInNotice_ = operation.number;
    }
    showStorageNotice(*document_, failureMessage(operation.kind, operation.error, previousPlanet), true);
}

void DiagnosticHud::updateStorage(const PlanetFrame& frame, bool runChanged) {
    if (!interactive_) {
        return;
    }
    const auto& operation = frame.storageOperation;
    updateStorageButtons(operation && operation->phase == OperationPhase::pending);
    if (saveBeforeQuit_.rejection != SaveBeforeQuit::Rejection::none) {
        return;
    }
    if (!operation) {
        if (runChanged) {
            showStorageNotice(*document_, "");
        }
        return;
    }
    const std::pair currentState{operation->number, operation->phase};
    if (displayedStorageState_ == currentState && !runChanged) {
        return;
    }
    displayedStorageState_ = currentState;
    const bool previousPlanet = operation->revision && operation->revision->runIdentity != frame.status.runIdentity;
    if (operation->phase == OperationPhase::pending) {
        showStorageNotice(*document_, pendingMessage(operation->kind, previousPlanet));
    } else if (operation->phase == OperationPhase::succeeded) {
        const std::string done = operation->kind == OperationKind::save ? "Planet saved." : "Planet loaded.";
        showStorageNotice(*document_, done);
    } else {
        showStorageFailure(*operation, previousPlanet);
    }
}

} // namespace derivean::application::ui
