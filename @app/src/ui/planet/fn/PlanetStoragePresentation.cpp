#include "planet/service/PlanetControl.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include <format>

namespace derivean::application::ui {
namespace {
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

void showStorageNotice(Rml::ElementDocument& document, const std::string& message, bool error = false) {
    element(document, "storageNotice").SetClass("error", error);
    label(document, "storageNotice", message);
    show(document, "storageNotice", !message.empty());
}

std::string pendingMessage(OperationKind kind) {
    return kind == OperationKind::save ? "Saving planet…" : "Loading planet…";
}

std::string failureMessage(OperationKind kind, std::string_view error) {
    return std::format("Could not {} planet. {}", kind == OperationKind::save ? "save" : "load", error);
}
} // namespace

void DiagnosticHud::updateStorageButtons(bool pending) {
    element(*document_, "savePlanet").SetClass("inactive", pending || !globeAvailable_);
    element(*document_, "loadPlanet").SetClass("inactive", pending);
}

void DiagnosticHud::requestStorage(OperationKind kind) {
    const bool saving = kind == OperationKind::save;
    auto& button = element(*document_, saving ? "savePlanet" : "loadPlanet");
    if (!planet_ || !button.IsVisible(true) || button.IsClassSet("inactive")) {
        return;
    }
    const auto request = saving ? planet_->savePlanet() : planet_->loadPlanet();
    if (!request) {
        showStorageNotice(*document_, failureMessage(kind, request.error()), true);
        return;
    }
    document_->Focus();
    updateStorageButtons(true);
    showStorageNotice(*document_, pendingMessage(kind));
}

void DiagnosticHud::updateStorage(const PlanetFrame& frame) {
    if (!interactive_) {
        return;
    }
    const auto& operation = frame.storageOperation;
    updateStorageButtons(operation && operation->phase == OperationPhase::pending);
    if (!operation) {
        if (displayedStorageState_) {
            displayedStorageState_.reset();
            showStorageNotice(*document_, "");
        }
        return;
    }
    const auto state = std::pair{operation->number, operation->phase};
    if (displayedStorageState_ == state) {
        return;
    }
    displayedStorageState_ = state;
    switch (operation->phase) {
    case OperationPhase::pending:
        showStorageNotice(*document_, pendingMessage(operation->kind));
        break;
    case OperationPhase::failed:
        showStorageNotice(*document_, failureMessage(operation->kind, operation->error), true);
        break;
    case OperationPhase::succeeded: {
        const auto action = operation->kind == OperationKind::save ? "Saved" : "Loaded";
        if (!operation->revision) {
            showStorageNotice(*document_, std::format("{} planet", action));
            break;
        }
        const auto& boundary = *operation->revision;
        const auto mode = boundary.time.mode == simulation::time::TimeMode::DeepTime ? "Deep Time" : "Day Time";
        showStorageNotice(*document_, std::format("{} step {} / {} · {} · Revision {}", action, boundary.time.step,
                                                  boundary.time.stepCount, mode, boundary.revision));
        break;
    }
    }
}
} // namespace derivean::application::ui
