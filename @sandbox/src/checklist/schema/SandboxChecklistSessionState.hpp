#pragma once

#include "checklist/constant/SandboxChecklistCatalog.hpp"
#include "checklist/schema/SandboxChecklistStatus.hpp"

#include <array>
#include <cstddef>
#include <string>

namespace derivean::sandbox {

struct SandboxChecklistProgressSummary {
    std::size_t passedCount = 0U;
    std::size_t failedCount = 0U;
    std::size_t pendingCount = sandboxChecklistItemCount;
    std::size_t totalCount = sandboxChecklistItemCount;
};

// Runtime QA session progress across all deduplicated Checklist items.
struct SandboxChecklistSessionState {
    std::array<SandboxChecklistStatus, sandboxChecklistItemCount> statuses{};
    std::size_t activeItemIndex = 0U;
    std::size_t activeVariantIndex = 0U;
    bool checklistSceneActive = false;
    std::string lastBugScreenshotPath{};
    std::string lastBugReportText{};

    [[nodiscard]] SandboxChecklistStatus statusAt(std::size_t itemIndex) const noexcept {
        return itemIndex < sandboxChecklistItemCount ? statuses[itemIndex] : SandboxChecklistStatus::Pending;
    }

    [[nodiscard]] SandboxChecklistProgressSummary summarizeProgress() const noexcept {
        SandboxChecklistProgressSummary summary{};
        summary.pendingCount = 0U;
        for (const SandboxChecklistStatus status : statuses) {
            if (status == SandboxChecklistStatus::Passed) {
                ++summary.passedCount;
            } else if (status == SandboxChecklistStatus::Failed) {
                ++summary.failedCount;
            } else {
                ++summary.pendingCount;
            }
        }
        return summary;
    }
};

} // namespace derivean::sandbox
