#pragma once

#include <cstdint>
#include <optional>

namespace derivean::application::ui {
struct SaveBeforeQuit {
    enum class Rejection { none, awaitingPresentation, blockedQuit };

    // Keep ownership of the save until the window closes or presents its failure.
    std::optional<std::uint64_t> deferredOperation;
    std::optional<std::uint64_t> presentedFailure;
    Rejection rejection = Rejection::none;
};
} // namespace derivean::application::ui
