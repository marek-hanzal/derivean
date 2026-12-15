#pragma once

#include "sample-time/schema/ExactSeconds.hpp"

#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

inline constexpr std::size_t exactTimeRecordBytes = sizeof(std::uint64_t) * 3U;

void appendExactTime(std::vector<std::byte>& bytes, const simulation::time::ExactSeconds& time);
[[nodiscard]] std::expected<simulation::time::ExactSeconds, std::string> takeExactTime(
    std::span<const std::byte>& bytes);

} // namespace derivean::engine::planetArchive
