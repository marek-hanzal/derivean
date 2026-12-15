#include "ui/constant/NoticeTimings.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <algorithm>
#include <string>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::updateFeedback() {
    const std::string_view message =
        !feedback_.empty() ? std::string_view{feedback_}
                           : (!calculationErrorDismissed_ ? std::string_view{calculationError_} : std::string_view{});
    show(*document_, "feedback", !message.empty());
    label(*document_, "feedbackText", std::string(message));
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::setFeedback(std::string message) {
    feedback_ = std::move(message);
    if (feedback_.empty()) {
        feedbackDeadlineNanoseconds_.reset();
    } else {
        feedbackDeadlineNanoseconds_ = SDL_GetTicksNS() + errorNoticeDurationNanoseconds;
    }
    updateFeedback();
}

void DiagnosticHud::dismissBanner(std::string_view bannerIdentifier) {
    if (bannerIdentifier == "storageNotice") {
        if (!storageNoticeDismissible_) {
            return;
        }
        if (displayedStorageState_ &&
            displayedStorageState_->second != engine::planetStorage::OperationPhase::pending) {
            dismissedStorageOperationNumber_ = displayedStorageState_->first;
        }
        clearStorageNotice();
        return;
    }
    if (bannerIdentifier == "feedback") {
        if (!feedback_.empty()) {
            feedback_.clear();
            feedbackDeadlineNanoseconds_.reset();
        }
        if (!calculationError_.empty()) {
            calculationErrorDismissed_ = true;
            calculationErrorDeadlineNanoseconds_.reset();
        }
        updateFeedback();
    }
}

void DiagnosticHud::clearTransientNotices() {
    feedback_.clear();
    feedbackDeadlineNanoseconds_.reset();
    calculationError_.clear();
    calculationErrorDismissed_ = false;
    calculationErrorDeadlineNanoseconds_.reset();
    updateFeedback();
    if (!storageNoticePending_) {
        if (displayedStorageState_ &&
            displayedStorageState_->second != engine::planetStorage::OperationPhase::pending) {
            dismissedStorageOperationNumber_ = displayedStorageState_->first;
        }
        clearStorageNotice();
    }
}

bool DiagnosticHud::pollNotices(std::optional<std::uint64_t> nowNanoseconds) {
    if (!document_) {
        return false;
    }
    const std::uint64_t now = nowNanoseconds.value_or(SDL_GetTicksNS());
    bool changed = false;
    if (storageNoticeDeadlineNanoseconds_ && now >= *storageNoticeDeadlineNanoseconds_) {
        if (displayedStorageState_ &&
            displayedStorageState_->second != engine::planetStorage::OperationPhase::pending) {
            dismissedStorageOperationNumber_ = displayedStorageState_->first;
        }
        clearStorageNotice();
        changed = true;
    }
    bool feedbackChanged = false;
    if (feedbackDeadlineNanoseconds_ && now >= *feedbackDeadlineNanoseconds_) {
        feedback_.clear();
        feedbackDeadlineNanoseconds_.reset();
        feedbackChanged = true;
    }
    if (calculationErrorDeadlineNanoseconds_ && now >= *calculationErrorDeadlineNanoseconds_) {
        calculationErrorDismissed_ = true;
        calculationErrorDeadlineNanoseconds_.reset();
        feedbackChanged = true;
    }
    if (feedbackChanged) {
        updateFeedback();
        changed = true;
    }
    return changed;
}

int DiagnosticHud::noticeWaitTimeoutMilliseconds(int maximumWaitMilliseconds,
                                                 std::optional<std::uint64_t> nowNanoseconds) const noexcept {
    if (maximumWaitMilliseconds <= 0) {
        return 0;
    }
    std::optional<std::uint64_t> earliestDeadline;
    const auto consider = [&](std::optional<std::uint64_t> deadline) noexcept {
        if (deadline && (!earliestDeadline || *deadline < *earliestDeadline)) {
            earliestDeadline = deadline;
        }
    };
    consider(storageNoticeDeadlineNanoseconds_);
    consider(feedbackDeadlineNanoseconds_);
    consider(calculationErrorDeadlineNanoseconds_);
    if (!earliestDeadline) {
        return maximumWaitMilliseconds;
    }
    const std::uint64_t now = nowNanoseconds.value_or(SDL_GetTicksNS());
    if (now >= *earliestDeadline) {
        return 1;
    }
    const std::uint64_t remainingNanoseconds = *earliestDeadline - now;
    const std::uint64_t remainingMilliseconds = (remainingNanoseconds + 999'999U) / 1'000'000U;
    return static_cast<int>(std::min<std::uint64_t>(static_cast<std::uint64_t>(maximumWaitMilliseconds),
                                                    std::max<std::uint64_t>(1U, remainingMilliseconds)));
}

} // namespace derivean::application::ui
