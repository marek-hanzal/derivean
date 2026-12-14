#pragma once

#include "planet-storage/schema/Operation.hpp"
#include <cstdint>
#include <optional>

namespace derivean::application::ui {
struct SaveBeforeQuit {
    std::optional<std::uint64_t> deferredOperation;
    std::optional<std::uint64_t> presentedFailure;
    bool rejectionAwaitingPresentation = false;
};

[[nodiscard]] bool allowQuit(SaveBeforeQuit& quit, const std::optional<engine::planetStorage::Operation>& operation);
[[nodiscard]] bool allowDeferredQuit(SaveBeforeQuit& quit,
                                     const std::optional<engine::planetStorage::Operation>& operation);
} // namespace derivean::application::ui
