#include "planet/service/PlanetControl.hpp"
#include "ui/constant/NoticeTimings.hpp"
#include "ui/planet/fn/Elements.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <RmlUi/Core/Context.h>
#include <algorithm>
#include <string>
#include <utility>

namespace derivean::application::ui {

void DiagnosticHud::updateFeedback() {
    const std::string_view message =
        !noticeBanner_.feedback.empty()
            ? std::string_view{noticeBanner_.feedback}
            : (!noticeBanner_.calculationErrorDismissed ? std::string_view{noticeBanner_.calculationError}
                                                        : std::string_view{});
    show(*document_, "feedback", !message.empty());
    label(*document_, "feedbackText", std::string(message));
    if (context_ != nullptr) {
        context_->Update();
    }
}

void DiagnosticHud::setFeedback(std::string message) {
    noticeBanner_.feedback = std::move(message);
    if (noticeBanner_.feedback.empty()) {
        noticeBanner_.feedbackDeadlineNanoseconds.reset();
    } else {
        noticeBanner_.feedbackDeadlineNanoseconds = SDL_GetTicksNS() + errorNoticeDurationNanoseconds;
    }
    updateFeedback();
}

void DiagnosticHud::dismissBanner(std::string_view bannerIdentifier) {
    if (bannerIdentifier == "storageNotice") {
        clearStorageNotice();
        return;
    }
    if (bannerIdentifier == "feedback") {
        if (!noticeBanner_.feedback.empty()) {
            noticeBanner_.feedback.clear();
            noticeBanner_.feedbackDeadlineNanoseconds.reset();
        }
        if (!noticeBanner_.calculationError.empty()) {
            noticeBanner_.calculationErrorDismissed = true;
            noticeBanner_.calculationErrorDeadlineNanoseconds.reset();
        }
        updateFeedback();
    }
}

void DiagnosticHud::clearTransientNotices() {
    noticeBanner_.feedback.clear();
    noticeBanner_.feedbackDeadlineNanoseconds.reset();
    noticeBanner_.calculationError.clear();
    noticeBanner_.calculationErrorDismissed = false;
    noticeBanner_.calculationErrorDeadlineNanoseconds.reset();
    updateFeedback();
    clearStorageNotice();
}

bool DiagnosticHud::pollNotices(std::optional<std::uint64_t> nowNanoseconds) {
    if (!document_) {
        return false;
    }
    const std::uint64_t now = nowNanoseconds.value_or(SDL_GetTicksNS());
    bool feedbackChanged = false;
    if (planet_ != nullptr) {
        if (auto transitionError = planet_->takePendingSurfaceTimeTransitionError(); transitionError) {
            setFeedback(std::move(*transitionError));
            return true;
        }
    }
    if (noticeBanner_.feedbackDeadlineNanoseconds && now >= *noticeBanner_.feedbackDeadlineNanoseconds) {
        noticeBanner_.feedback.clear();
        noticeBanner_.feedbackDeadlineNanoseconds.reset();
        feedbackChanged = true;
    }
    if (noticeBanner_.calculationErrorDeadlineNanoseconds &&
        now >= *noticeBanner_.calculationErrorDeadlineNanoseconds) {
        noticeBanner_.calculationErrorDismissed = true;
        noticeBanner_.calculationErrorDeadlineNanoseconds.reset();
        feedbackChanged = true;
    }
    if (noticeBanner_.storageNoticeDeadlineNanoseconds && now >= *noticeBanner_.storageNoticeDeadlineNanoseconds) {
        clearStorageNotice();
        feedbackChanged = true;
    }
    if (feedbackChanged) {
        updateFeedback();
        return true;
    }
    return false;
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
    consider(noticeBanner_.feedbackDeadlineNanoseconds);
    consider(noticeBanner_.calculationErrorDeadlineNanoseconds);
    consider(noticeBanner_.storageNoticeDeadlineNanoseconds);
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
