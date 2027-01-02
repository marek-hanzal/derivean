#pragma once

#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::sandbox {

enum class SandboxDrawerTab : std::uint8_t {
    ShowcaseIslands = 0U,
    VisualChecklist = 1U,
};

[[nodiscard]] constexpr std::string_view sandboxDrawerTabIdentifier(SandboxDrawerTab tab) noexcept {
    switch (tab) {
    case SandboxDrawerTab::ShowcaseIslands:
        return "islands";
    case SandboxDrawerTab::VisualChecklist:
        return "checklist";
    }
    return "islands";
}

[[nodiscard]] constexpr std::optional<SandboxDrawerTab> parseSandboxDrawerTab(std::string_view identifier) noexcept {
    if (identifier == "islands") {
        return SandboxDrawerTab::ShowcaseIslands;
    }
    if (identifier == "checklist") {
        return SandboxDrawerTab::VisualChecklist;
    }
    return std::nullopt;
}

} // namespace derivean::sandbox
