#include "ui/fn/SaveBeforeQuit.hpp"

namespace derivean::application::ui {
namespace {
using engine::planetStorage::Operation;
using engine::planetStorage::OperationKind;
using engine::planetStorage::OperationPhase;

bool isDeferredSave(const SaveBeforeQuit& quit, const std::optional<Operation>& operation) {
    return operation && operation->kind == OperationKind::save && operation->number == quit.deferredOperation;
}
} // namespace

bool holdsStorageForQuit(const SaveBeforeQuit& quit) {
    return quit.rejection != SaveBeforeQuit::Rejection::none || quit.deferredOperation.has_value();
}

bool allowQuit(SaveBeforeQuit& quit, const std::optional<Operation>& operation) {
    if (quit.rejection != SaveBeforeQuit::Rejection::none) {
        quit.rejection = SaveBeforeQuit::Rejection::blockedQuit;
        return false;
    }
    if (quit.deferredOperation && !isDeferredSave(quit, operation)) {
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
    return isDeferredSave(quit, operation) && operation->phase == OperationPhase::succeeded;
}

bool needsQuitFailurePresentation(const SaveBeforeQuit& quit, const std::optional<Operation>& operation) {
    return quit.rejection == SaveBeforeQuit::Rejection::blockedQuit ||
           (isDeferredSave(quit, operation) && operation->phase == OperationPhase::failed);
}

void acknowledgeSaveFailure(SaveBeforeQuit& quit, std::uint64_t operationNumber) {
    quit.presentedFailure = operationNumber;
    if (quit.deferredOperation == operationNumber) {
        quit.deferredOperation.reset();
    }
}
} // namespace derivean::application::ui
