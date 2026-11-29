#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::render {

struct ResourceView {
    const uint8_t* data{};
    size_t size{};

    [[nodiscard]] bool empty() const noexcept { return !data || size == 0; }
    [[nodiscard]] std::string_view text() const noexcept {
        return empty() ? std::string_view{} : std::string_view{reinterpret_cast<const char*>(data), size};
    }
};

// Looks up a build-time embedded shader, texture, font, catalog, or UI document directly from read-only binary memory.
ResourceView getResource(std::string_view path) noexcept;

} // namespace derivean::render
