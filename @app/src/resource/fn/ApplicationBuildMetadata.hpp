#pragma once

#include <string_view>

namespace derivean::application {

// Returns the short Git commit hash captured at build time, or "unknown" when Git metadata is unavailable.
[[nodiscard]] std::string_view applicationBuildCommitShortHash() noexcept;

} // namespace derivean::application
