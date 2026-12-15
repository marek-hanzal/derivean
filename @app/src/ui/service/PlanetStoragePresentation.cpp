#include "planet/service/PlanetControl.hpp"
#include "ui/constant/NoticeTimings.hpp"
#include "ui/fn/SaveBeforeQuit.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <format>

namespace derivean::application::ui {
namespace {

using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

std::string pendingMessage(OperationKind kind, bool previousPlanet = false) {
    return std::format("{} {}…", kind == OperationKind::save ? "Saving" : "Loading",
                       previousPlanet ? "previous planet" : "planet");
}

std::string failureMessage(OperationKind kind, std::string_view error, bool previousPlanet = false) {
    return std::format("Could not {} {}. {}", kind == OperationKind::save ? "save" : "load",
                       previousPlanet ? "previous planet" : "planet", error);
}

} // namespace

void DiagnosticHud::showStorageNotice(const std::string& message, bool error, bool dismissible,
                                      std::uint64_t durationNanoseconds) {
    if (message.empty()) {
        clearStorageNotice();
        return;
    }
    auto& notice = element(*document_, "storageNotice");
    notice.SetClass("error", error);
    notice.SetClass("pending", !dismissible);
    label(*document_, "storageNoticeText", message);
    show(*document_, "dismissStorageNotice", dismissible);
    show(*document_, "storageNotice", true);
    storageNoticeDismissible_ = dismissible;
    storageNoticePending_ = !dismissible;
    if (durationNanoseconds > 0U) {
        storageNoticeDeadlineNanoseconds_ = SDL_GetTicksNS() + durationNanoseconds;
    } else {
        storageNoticeDeadlineNanoseconds_.reset();
    }
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::clearStorageNotice() {
    auto& notice = element(*document_, "storageNotice");
    notice.SetClass("error", false);
    notice.SetClass("pending", false);
    label(*document_, "storageNoticeText", "");
    show(*document_, "storageNotice", false);
    storageNoticeDismissible_ = false;
    storageNoticePending_ = false;
    storageNoticeDeadlineNanoseconds_.reset();
    if (context_ != nullptr) {
        context_->Update();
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
    if (saveBeforeQuit_.rejection == SaveBeforeQuit::Rejection::none && status.operation &&
        needsQuitFailurePresentation(saveBeforeQuit_, status.operation)) {
        if (dismissedStorageOperationNumber_ == status.operation->number) {
            dismissedStorageOperationNumber_.reset();
        }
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
    const bool storageReady = planet_ != nullptr && planet_->storageAvailable();
    const bool savedPlanetAvailable = storageReady && planet_->hasSavedPlanet();
    const bool blocked = pending || holdsStorageForQuit(saveBeforeQuit_);
    const bool saveInactive = blocked || !storageReady || !globeAvailable_;
    const bool loadInactive = blocked || !savedPlanetAvailable;
    element(*document_, "savePlanet").SetClass("inactive", saveInactive);
    element(*document_, "menuSavePlanet").SetClass("inactive", saveInactive);
    element(*document_, "loadPlanet").SetClass("inactive", loadInactive);
    element(*document_, "menuLoadPlanet").SetClass("inactive", loadInactive);
}

void DiagnosticHud::requestStorage(OperationKind kind) {
    const bool saving = kind == OperationKind::save;
    auto& primaryButton = element(*document_, saving ? "savePlanet" : "loadPlanet");
    auto& menuButton = element(*document_, saving ? "menuSavePlanet" : "menuLoadPlanet");
    const bool disabled = primaryButton.IsClassSet("inactive") || menuButton.IsClassSet("inactive");
    const bool allowedInCurrentState =
        saving ? (displayedRun_ != 0U && globeAvailable_ && !setupVisible_) : (!setupVisible_ || !customSetup_);
    if (!planet_ || disabled || !allowedInCurrentState || holdsStorageForQuit(saveBeforeQuit_)) {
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
        showStorageNotice(failureMessage(kind, request.error()), true, true, errorNoticeDurationNanoseconds);
        return;
    }
    dismissedStorageOperationNumber_.reset();
    document_->Focus();
    updateStorageButtons(true);
    showStorageNotice(pendingMessage(kind), false, false, 0U);
}

void DiagnosticHud::showStorageFailure(const Operation& operation, bool previousPlanet) {
    if (operation.kind == OperationKind::save) {
        saveFailureInNotice_ = operation.number;
    }
    showStorageNotice(failureMessage(operation.kind, operation.error, previousPlanet), true, true,
                      errorNoticeDurationNanoseconds);
}

void DiagnosticHud::updateStorage(const PlanetFrame& frame, bool runChanged) {
    if (!interactive_) {
        return;
    }
    const auto& operation = frame.storageOperation;
    const bool pending = operation && operation->phase == OperationPhase::pending;
    const std::optional<std::pair<std::uint64_t, OperationPhase>> currentState =
        operation ? std::optional{std::pair{operation->number, operation->phase}} : std::nullopt;
    if (planet_ && (runChanged || displayedStorageState_ != currentState)) {
        planet_->refreshSavedPlanetAvailability();
    }
    updateStorageButtons(pending);
    if (saveBeforeQuit_.rejection != SaveBeforeQuit::Rejection::none) {
        return;
    }
    if (!operation) {
        if (runChanged) {
            clearStorageNotice();
        }
        return;
    }
    if (dismissedStorageOperationNumber_ == operation->number) {
        clearStorageNotice();
        return;
    }
    const bool previousPlanet = operation->revision && operation->revision->runIdentity != frame.status.runIdentity;
    if (displayedStorageState_ == currentState) {
        if (runChanged && !pending) {
            dismissedStorageOperationNumber_ = operation->number;
            clearStorageNotice();
        } else if (runChanged && pending) {
            showStorageNotice(pendingMessage(operation->kind, previousPlanet), false, false, 0U);
        }
        return;
    }
    displayedStorageState_ = currentState;
    if (pending) {
        showStorageNotice(pendingMessage(operation->kind, previousPlanet), false, false, 0U);
    } else if (operation->phase == OperationPhase::succeeded) {
        const std::string done = operation->kind == OperationKind::save ? "Planet saved." : "Planet loaded.";
        showStorageNotice(done, false, true, infoNoticeDurationNanoseconds);
    } else {
        showStorageFailure(*operation, previousPlanet);
    }
}

} // namespace derivean::application::ui
