#include "planet/service/PlanetControl.hpp"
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

bool holdsStorageForQuit(const SaveBeforeQuit& quit) {
    return quit.rejectionAwaitingPresentation || quit.deferredOperation.has_value();
}

bool allowQuit(SaveBeforeQuit& quit, const std::optional<Operation>& operation) {
    if (quit.rejectionAwaitingPresentation ||
        (quit.deferredOperation && (!operation || operation->number != quit.deferredOperation))) {
        return false;
    }
    if (!operation || operation->kind != OperationKind::save) {
        return true;
    }
    if (operation->phase == OperationPhase::pending ||
        (operation->phase == OperationPhase::failed && quit.presentedFailure != operation->number)) {
        quit.deferredOperation = operation->number;
        return false;
    }
    return true;
}

bool allowDeferredQuit(const SaveBeforeQuit& quit, const std::optional<Operation>& operation) {
    return quit.deferredOperation && operation && operation->number == quit.deferredOperation &&
           operation->phase == OperationPhase::succeeded;
}

void acknowledgeSaveFailure(SaveBeforeQuit& quit, std::uint64_t operationNumber) {
    quit.presentedFailure = operationNumber;
    if (quit.deferredOperation == operationNumber) {
        quit.deferredOperation.reset();
    }
}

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
    if (!saveBeforeQuit_.rejectionAwaitingPresentation && status.operation &&
        status.operation->number == saveBeforeQuit_.deferredOperation &&
        status.operation->phase == OperationPhase::failed) {
        const auto& revision = status.operation->revision;
        showStorageFailure(*status.operation, revision && revision->runIdentity != status.run.runIdentity);
    }
}

void DiagnosticHud::pollQuitAfterSave() {
    if (saveBeforeQuit_.deferredOperation && allowDeferredQuit(saveBeforeQuit_, planet_->readWithStorage().operation)) {
        running_ = false;
    }
}

bool DiagnosticHud::windowFramePresented(const PlanetFrame& frame) {
    const bool held = holdsStorageForQuit(saveBeforeQuit_);
    if (saveBeforeQuit_.rejectionAwaitingPresentation) {
        saveBeforeQuit_.rejectionAwaitingPresentation = false;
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
            saveBeforeQuit_.rejectionAwaitingPresentation = true;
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
    if (saveBeforeQuit_.rejectionAwaitingPresentation) {
        return;
    }
    if (!operation) {
        if (displayedStorageState_) {
            displayedStorageState_.reset();
            saveFailureInNotice_.reset();
            showStorageNotice(*document_, "");
        }
        return;
    }
    const auto state = std::pair{operation->number, operation->phase};
    if (!runChanged && displayedStorageState_ == state) {
        return;
    }
    displayedStorageState_ = state;
    saveFailureInNotice_.reset();
    const bool saving = operation->kind == OperationKind::save;
    const bool previousPlanet =
        saving && operation->revision && operation->revision->runIdentity != frame.status.runIdentity;
    switch (operation->phase) {
    case OperationPhase::pending:
        showStorageNotice(*document_, pendingMessage(operation->kind, previousPlanet));
        break;
    case OperationPhase::failed:
        showStorageFailure(*operation, previousPlanet);
        break;
    case OperationPhase::succeeded: {
        if (!saving && frame.status.origin != operation->revision) {
            showStorageNotice(*document_, "");
            break;
        }
        const auto action = saving ? "Saved" : "Loaded";
        if (!operation->revision) {
            showStorageNotice(*document_, std::format("{} planet", action));
            break;
        }
        const auto& boundary = *operation->revision;
        const auto mode = boundary.time.mode == simulation::time::TimeMode::DeepTime ? "Deep Time" : "Day Time";
        const auto summary = previousPlanet ? "Saved previous planet · Step" : saving ? "Saved step" : "Loaded step";
        showStorageNotice(*document_, std::format("{} {} / {} · {} · Revision {}", summary, boundary.time.step,
                                                  boundary.time.stepCount, mode, boundary.revision));
        break;
    }
    }
}
} // namespace derivean::application::ui
