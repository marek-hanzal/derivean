#pragma once

#include "planet-storage/schema/Operation.hpp"
#include "ui/schema/SaveBeforeQuit.hpp"

namespace derivean::application::ui {
[[nodiscard]] bool holdsStorageForQuit(const SaveBeforeQuit& quit);
[[nodiscard]] bool allowQuit(SaveBeforeQuit& quit, const std::optional<engine::planetStorage::Operation>& operation);
[[nodiscard]] bool allowDeferredQuit(const SaveBeforeQuit& quit,
                                     const std::optional<engine::planetStorage::Operation>& operation);
[[nodiscard]] bool needsQuitFailurePresentation(const SaveBeforeQuit& quit,
                                                const std::optional<engine::planetStorage::Operation>& operation);
void acknowledgeSaveFailure(SaveBeforeQuit& quit, std::uint64_t operationNumber);
} // namespace derivean::application::ui
