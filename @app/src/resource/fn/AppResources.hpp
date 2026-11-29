#pragma once

#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::app {

struct AppResourceView {
    const uint8_t* data{};
    size_t size{};

    [[nodiscard]] bool empty() const noexcept { return !data || size == 0; }
};

// Looks up a build-time embedded font or RML/RCSS UI document directly from read-only binary memory.
AppResourceView getAppResource(std::string_view path) noexcept;

} // namespace derivean::app
