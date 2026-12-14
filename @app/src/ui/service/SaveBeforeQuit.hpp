#pragma once

#include "planet-storage/schema/Operation.hpp"
#include <cstdint>
#include <optional>

namespace derivean::application::ui {
struct SaveBeforeQuit {
    // Keep ownership of the save until the window closes or presents its failure.
    std::optional<std::uint64_t> deferredOperation;
    std::optional<std::uint64_t> presentedFailure;
    bool rejectionAwaitingPresentation = false;
};

[[nodiscard]] bool holdsStorageForQuit(const SaveBeforeQuit& quit);
[[nodiscard]] bool allowQuit(SaveBeforeQuit& quit, const std::optional<engine::planetStorage::Operation>& operation);
[[nodiscard]] bool allowDeferredQuit(const SaveBeforeQuit& quit,
                                     const std::optional<engine::planetStorage::Operation>& operation);
void acknowledgeSaveFailure(SaveBeforeQuit& quit, std::uint64_t operationNumber);
} // namespace derivean::application::ui
