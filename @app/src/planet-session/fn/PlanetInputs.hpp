#pragma once

#include <charconv>
#include <cstdint>
#include <optional>
#include <string_view>

namespace derivean::application {

[[nodiscard]] inline std::optional<std::uint64_t> parsePlanetInput(std::string_view text) {
    std::uint64_t value = 0;
    const auto result = std::from_chars(text.data(), text.data() + text.size(), value);
    if (result.ec != std::errc{} || result.ptr != text.data() + text.size()) {
        return std::nullopt;
    }
    return value;
}

} // namespace derivean::application
