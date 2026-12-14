#pragma once
#include <cstdint>
#include <expected>
#include <limits>
#include <string>

namespace derivean::engine::planetRun {
[[nodiscard]] inline std::expected<std::uint64_t, std::string> restoredRunIdentity(std::uint64_t firstAvailable,
                                                                                    std::uint64_t origin) {
    if (firstAvailable != origin) {
        return firstAvailable;
    }
    if (firstAvailable == std::numeric_limits<std::uint64_t>::max()) {
        return std::unexpected("Planet run identity exhausted");
    }
    return firstAvailable + 1;
}
} // namespace derivean::engine::planetRun
