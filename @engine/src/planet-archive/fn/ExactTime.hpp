#pragma once
#include "sample-time/schema/ExactSeconds.hpp"
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::engine::planetArchive {

// The decoder consumes one canonical nonnegative rational from the front of bytes.
[[nodiscard]] std::expected<void, std::string> appendExactSeconds(std::vector<std::byte>& bytes,
                                                                  const simulation::time::ExactSeconds& time);
[[nodiscard]] std::expected<simulation::time::ExactSeconds, std::string> takeExactSeconds(
    std::span<const std::byte>& bytes);

} // namespace derivean::engine::planetArchive
