#pragma once

#include <cstdint>
#include <optional>
#include <string>

namespace derivean::application::ui {

struct HudNoticeBannerState {
    std::string feedback;
    std::optional<std::uint64_t> feedbackDeadlineNanoseconds;
    std::string calculationError;
    bool calculationErrorDismissed = false;
    std::optional<std::uint64_t> calculationErrorDeadlineNanoseconds;
    std::optional<std::uint64_t> storageNoticeDeadlineNanoseconds;
};

} // namespace derivean::application::ui
