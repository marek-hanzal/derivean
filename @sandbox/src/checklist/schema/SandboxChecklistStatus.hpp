#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

// Verification state recorded by a user or QA agent for one visual checklist item.
enum class SandboxChecklistStatus : std::uint8_t {
    Pending = 0U,
    Passed = 1U,
    Failed = 2U,
};

[[nodiscard]] constexpr std::string_view sandboxChecklistStatusIdentifier(SandboxChecklistStatus status) noexcept {
    switch (status) {
    case SandboxChecklistStatus::Pending:
        return "pending";
    case SandboxChecklistStatus::Passed:
        return "ok";
    case SandboxChecklistStatus::Failed:
        return "bug";
    }
    return "pending";
}

[[nodiscard]] constexpr std::string_view sandboxChecklistStatusBadgeText(SandboxChecklistStatus status) noexcept {
    switch (status) {
    case SandboxChecklistStatus::Pending:
        return "[ ]";
    case SandboxChecklistStatus::Passed:
        return "[✓ OK]";
    case SandboxChecklistStatus::Failed:
        return "[✗ BUG]";
    }
    return "[ ]";
}

[[nodiscard]] constexpr std::string_view sandboxChecklistStatusCompactBadge(SandboxChecklistStatus status) noexcept {
    switch (status) {
    case SandboxChecklistStatus::Pending:
        return "[ ]";
    case SandboxChecklistStatus::Passed:
        return "[✓]";
    case SandboxChecklistStatus::Failed:
        return "[✗]";
    }
    return "[ ]";
}

[[nodiscard]] constexpr SandboxChecklistStatus nextCycledSandboxChecklistStatus(
    SandboxChecklistStatus status) noexcept {
    switch (status) {
    case SandboxChecklistStatus::Pending:
        return SandboxChecklistStatus::Passed;
    case SandboxChecklistStatus::Passed:
        return SandboxChecklistStatus::Failed;
    case SandboxChecklistStatus::Failed:
        return SandboxChecklistStatus::Pending;
    }
    return SandboxChecklistStatus::Pending;
}

[[nodiscard]] constexpr std::optional<SandboxChecklistStatus> parseSandboxChecklistStatus(
    std::string_view identifier) noexcept {
    if (identifier == "pending" || identifier == "reset" || identifier == "unchecked") {
        return SandboxChecklistStatus::Pending;
    }
    if (identifier == "ok" || identifier == "passed" || identifier == "pass") {
        return SandboxChecklistStatus::Passed;
    }
    if (identifier == "bug" || identifier == "failed" || identifier == "fail") {
        return SandboxChecklistStatus::Failed;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
