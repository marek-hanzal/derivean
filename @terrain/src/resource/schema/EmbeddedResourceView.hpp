#pragma once

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::terrain {

struct EmbeddedResourceView {
    const std::uint8_t* dataPointer = nullptr;
    std::size_t byteCount = 0;

    [[nodiscard]] bool isEmpty() const noexcept {
        return dataPointer == nullptr || byteCount == 0;
    }

    [[nodiscard]] std::span<const std::byte> asBytes() const noexcept {
        if (isEmpty()) {
            return {};
        }
        return std::as_bytes(std::span<const std::uint8_t>{dataPointer, byteCount});
    }
};

} // namespace derivean::terrain
