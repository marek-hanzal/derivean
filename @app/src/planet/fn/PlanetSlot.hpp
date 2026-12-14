#pragma once
#include <expected>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>

namespace derivean::application {
[[nodiscard]] std::expected<std::filesystem::path, std::string> planetSlot(std::optional<std::string_view> name);

// Resolve a validated slot on the storage worker. SDL can create the preference directory here.
[[nodiscard]] std::expected<std::filesystem::path, std::string> resolvePlanetSlot(const std::filesystem::path& slot,
                                                                                  bool saving);
} // namespace derivean::application
